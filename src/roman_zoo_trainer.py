#!/usr/bin/env python
"""roman-zoo-trainer: one labelling app for every program; it trains the
model roman-phot uses to reject artifacts among extended sources (issue #235).

roman-phot already writes one labelling page per exposure
(`zoo/{exp}_zoo.html`, roman_zoo_label). This tool works across all of
them:

  roman-zoo-trainer serve ROOT [--program 1084]
      finds every *_zoo.html under ROOT (a roman-phot output root, a
      program folder, or single pages), and serves one app that hands you
      batches of candidate extended sources: from the program you pick in
      the app, or from a random program. You click artifacts / stars /
      galaxies; every click goes to ONE label file (the store, by default
      ~/.roman-mast-tools/zoo/, or $ROMAN_ZOO_STORE). Every --retrain-every labels the model is
      refitted and the next batches favour the objects it is least sure
      about (uncertainty sampling), with a share of random ones so it keeps
      seeing the whole population.

  roman-zoo-trainer train [--store DIR]
      refits the model from the store without the app, and writes the
      report plus a learning curve (held-out accuracy against number of
      labels).

  roman-phot ...
      uses the default store's model (class_model.json) by default when
      it exists: extended rows the model scores below its threshold get
      ext_flag 'model_doubt' (--class-model-action remove: artifact table).
      --no-class-model turns it off; --class-model PATH picks another one.

The model is roman_zoo_label's: class-balanced logistic regression (galaxy
vs not) on the classifier's PSF-relative numbers, fitted on labelled rows
of the extended table only. Labels from the store can also be applied
object by object with roman-phot --zoo-labels ~/.roman-mast-tools/zoo.

See docs/reference/program-tools.md (roman-zoo-trainer).
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
import os
import random
import re
import sys
import threading
from collections import OrderedDict

import numpy as np

import roman_cmdlog
import roman_zoo_label as zl

# The label/model store lives with the command log, outside the repository
# (a pip-installed package has no repo folder): ~/.roman-mast-tools/zoo, or
# $ROMAN_ZOO_STORE.
STORE_DIR = os.environ.get('ROMAN_ZOO_STORE') or os.path.join(os.path.expanduser('~'), '.roman-mast-tools', 'zoo')
LABELS_NAME = 'zoo_labels.csv'       # *zoo_labels*.csv: roman-phot --zoo-labels DIR finds it
MODEL_NAME = 'class_model.json'      # roman-phot's default --class-model
HISTORY_NAME = 'history.csv'
STORE_COLS = zl.CSV_COLS + ('program', 'page')
HISTORY_COLS = ('fitted_at', 'n_labels', 'n_model', 'n_model_galaxy', 'n_model_not_galaxy',
                'threshold', 'cv_balanced_accuracy', 'cv_galaxy_kept', 'cv_not_galaxy_removed',
                'n_programs', 'n_exposures')


def _log(msg):
    print(f'[roman_zoo_trainer] {msg}', file=sys.stderr)


# roman-phot applies the store's model by default only when it is this good
# (an explicit --class-model applies any model). On 1062 a model fitted on
# 16 non-galaxies flagged 21 % of the extended rows, nearly all of them
# galaxies, and 97 % of those at mag 18-19.
DEFAULT_MIN_PER_CLASS = 50
DEFAULT_MIN_GALAXY_KEPT = 0.9


def default_model_status(model):
    """(ok, why) for a model dict: may roman-phot use it without being asked?"""
    if not model:
        return False, 'no model'
    ng, nn = int(model.get('n_galaxy') or 0), int(model.get('n_not_galaxy') or 0)
    kept = (model.get('cv') or {}).get('galaxy_kept')
    if ng < DEFAULT_MIN_PER_CLASS or nn < DEFAULT_MIN_PER_CLASS:
        return False, (f'fitted on {ng} galaxies and {nn} non-galaxies; the default needs '
                       f'>= {DEFAULT_MIN_PER_CLASS} of each')
    if kept is None or not kept >= DEFAULT_MIN_GALAXY_KEPT:
        return False, (f'cross-validated galaxies kept {kept if kept is None else f"{kept:.0%}"}; '
                       f'the default needs >= {DEFAULT_MIN_GALAXY_KEPT:.0%}')
    rem = (model.get('cv') or {}).get('not_galaxy_removed')
    return True, (f'fitted on {ng} galaxies and {nn} non-galaxies, cross-validated: galaxies '
                  f'kept {kept:.0%}, non-galaxies removed {rem:.0%}' if rem is not None else '')


def default_model_path(quiet=True):
    """roman-phot's default --class-model: <store>/class_model.json (STORE_DIR) if it
    exists and passes default_model_status, else None."""
    p = os.path.join(STORE_DIR, MODEL_NAME)
    if not os.path.isfile(p):
        return None
    try:
        with open(p) as fh:
            ok, why = default_model_status(json.load(fh))
    except (OSError, ValueError) as exc:
        ok, why = False, f'unreadable ({exc})'
    if not quiet:
        print(f'[roman_phot] class model {p}: ' + ('used by default (--no-class-model to skip); '
              if ok else 'NOT used by default: ') + why, file=sys.stderr)
    return p if ok else None


# ---------------------------------------------------------------------------
# The pool: every roman-phot zoo page under the roots
# ---------------------------------------------------------------------------

def _norm_program(p):
    """'1062', '01062', 1062 -> '01062' (roman-phot's folder name)."""
    s = str(p).strip()
    return s.zfill(5) if s.isdigit() else s


def _program_of(path, exp_label):
    parts = os.path.normpath(path).split(os.sep)
    if 'exposures' in parts:
        i = parts.index('exposures')
        if i > 0:
            return _norm_program(parts[i - 1])
    m = re.match(r'(\d{5})\d{14}_', exp_label)      # visit id: PPPPP + 14 digits
    return m.group(1) if m else 'unknown'


def find_pages(roots):
    """[{path, exp_label, program}] for every *_zoo.html under the roots.
    The usual layouts (<root>/<program>/exposures/<exp>/zoo/, a program
    folder, an exposure folder) are globbed directly; anything else is
    searched recursively."""
    import glob
    out, seen = [], set()
    for root in roots:
        root = os.path.abspath(os.path.expanduser(root))
        if os.path.isfile(root):
            hits = [root]
        else:
            hits = []
            for pat in ('*/exposures/*/zoo/*_zoo.html', 'exposures/*/zoo/*_zoo.html',
                        'zoo/*_zoo.html', '*_zoo.html'):
                hits += glob.glob(os.path.join(root, pat))
            if not hits:
                hits = glob.glob(os.path.join(root, '**', '*_zoo.html'), recursive=True)
        for h in sorted(hits):
            h = os.path.realpath(h)
            if h in seen:
                continue
            seen.add(h)
            exp = os.path.basename(h)[:-len('_zoo.html')]
            out.append(dict(path=h, exp_label=exp, program=_program_of(h, exp)))
    return out


def read_page(path):
    """The page's data blob (the ZOO object written by write_zoo_html)."""
    with open(path, encoding='utf-8') as fh:
        text = fh.read()
    i = text.index('const ZOO = ') + len('const ZOO = ')
    j = text.index(';</script>', i)
    return json.loads(text[i:j])


def row_key(exp_label, r):
    """Same key as roman_zoo_label.read_labels: newest label per object."""
    return (exp_label, r['t'], int(r['sca']), round(float(r['x']), 1), round(float(r['y']), 1))


def key_str(k):
    return '|'.join(map(str, k))


class Pool:
    """Candidate extended sources from the zoo pages, a page at a time (a
    page of a full exposure holds tens of thousands of stamps, so only the
    `cache` most recent ones are kept in memory)."""

    def __init__(self, roots, *, tables=('extended',), cache=2, seed=None):
        self.pages = find_pages(roots)
        self.tables = tuple(tables)
        self.by_program = OrderedDict()
        for p in self.pages:
            self.by_program.setdefault(p['program'], []).append(p)
        self.by_program = OrderedDict(sorted(self.by_program.items()))
        self._cache = OrderedDict()
        self._ncache = max(1, cache)
        self.rng = random.Random(seed)

    def candidates(self, page):
        """Rows of the page whose table is in `tables` (any tab), one per
        object, each with exp_label / program / page / tab / key added."""
        path = page['path']
        if path in self._cache:
            self._cache.move_to_end(path)
            return self._cache[path]
        data = read_page(path)
        exp = data.get('exp_label') or page['exp_label']
        feats = data.get('features') or list(zl.FEATURES)
        if list(feats) != list(zl.FEATURES):
            _log(f'WARNING: {path}: features {feats} != {list(zl.FEATURES)}; page skipped')
            rows = []
        else:
            rows, seen = [], set()
            for tab, t in (data.get('tabs') or {}).items():
                for r in t.get('rows', []):
                    if r.get('t') not in self.tables:
                        continue
                    k = row_key(exp, r)
                    if k in seen:
                        continue
                    seen.add(k)
                    r = dict(r, exp_label=exp, program=page['program'], page=path, tab=tab,
                             key=key_str(k))
                    rows.append(r)
        self._cache[path] = rows
        while len(self._cache) > self._ncache:
            self._cache.popitem(last=False)
        return rows

    def pick_pages(self, program=None, k=2):
        """`k` random pages: of `program`, or of random programs (each
        program equally likely, whatever its number of exposures)."""
        if program:
            pages = self.by_program.get(_norm_program(program), [])
            return self.rng.sample(pages, min(k, len(pages)))
        progs = list(self.by_program)
        out = []
        for _ in range(k):
            if progs:
                out.append(self.rng.choice(self.by_program[self.rng.choice(progs)]))
        return list({p['path']: p for p in out}.values())

    def batch(self, n, *, program=None, labelled=(), model=None, explore=0.3, pages=2,
              tries=4):
        """`n` unlabelled candidates. Without a model: random. With one: a
        share 1 - `explore` of the ones whose P(galaxy) is closest to the
        model's threshold (uncertainty sampling; only where the model acts,
        snr_est >= its snr_min), the rest random. Each row gets `why`
        ('uncertain' / 'random') and `p` (P(galaxy), None without a model)."""
        labelled = set(labelled)
        cand = []
        for _ in range(tries):
            for pg in self.pick_pages(program, pages):
                have = {r['key'] for r in cand}
                cand += [r for r in self.candidates(pg)
                         if r['key'] not in labelled and r['key'] not in have]
            if len(cand) >= n:
                break
        if not cand:
            return []
        p = np.full(len(cand), np.nan)
        if model is not None:
            X = np.array([[np.nan if v is None else float(v) for v in r['f']] for r in cand], float)
            p = zl.p_galaxy(model, X)
        n_unc = 0 if model is None else int(round(n * (1 - explore)))
        order = list(range(len(cand)))
        chosen = []
        if n_unc:
            thr = model.get('threshold', 0.5)
            snr = np.array([np.nan if r.get('snr') is None else float(r['snr']) for r in cand])
            smin = model.get('snr_min')
            acts = snr >= smin if smin is not None else np.ones(len(cand), bool)
            # |logit p - logit thr|: distance to the decision boundary.
            lg = lambda v: np.log(np.clip(v, 1e-6, 1 - 1e-6) / (1 - np.clip(v, 1e-6, 1 - 1e-6)))
            dist = np.where(acts & np.isfinite(p), np.abs(lg(p) - lg(thr)), np.inf)
            for i in np.argsort(dist, kind='stable')[:n_unc]:
                if np.isfinite(dist[i]):
                    chosen.append((int(i), 'uncertain'))
        taken = {i for i, _ in chosen}
        rest = [i for i in order if i not in taken]
        self.rng.shuffle(rest)
        chosen += [(i, 'random') for i in rest[:n - len(chosen)]]
        out = []
        for i, why in chosen:
            r = dict(cand[i], why=why, p=None if not np.isfinite(p[i]) else round(float(p[i]), 3))
            out.append(r)
        return out


# ---------------------------------------------------------------------------
# The store: one label file, the model, its history
# ---------------------------------------------------------------------------

class Store:
    """~/.roman-mast-tools/zoo/ (or --store): zoo_labels.csv (append-only, newest label
    per object wins, '' = erased), class_model.json + report, history.csv."""

    def __init__(self, folder=STORE_DIR):
        self.dir = os.path.abspath(os.path.expanduser(folder))
        os.makedirs(self.dir, exist_ok=True)
        self.labels_path = os.path.join(self.dir, LABELS_NAME)
        self.model_path = os.path.join(self.dir, MODEL_NAME)
        self.history_path = os.path.join(self.dir, HISTORY_NAME)
        self.lock = threading.Lock()

    def labels(self, extra=()):
        """Newest non-erased label per object (roman_zoo_label.read_labels)
        from the store plus `extra` label files / folders."""
        paths = ([self.labels_path] if os.path.exists(self.labels_path) else []) + list(extra)
        return zl.read_labels(paths) if paths else []

    def labelled_keys(self, extra=()):
        return {key_str((r['exp_label'], r['table'], int(r['sca']), round(float(r['x']), 1),
                         round(float(r['y']), 1))) for r in self.labels(extra)}

    def append(self, row, label):
        """One label (or '' to erase) for a pool row."""
        rec = dict(exp_label=row['exp_label'], table=row['t'], sca=row['sca'], x=row['x'],
                   y=row['y'], ra=row.get('ra'), dec=row.get('dec'), mag=row.get('mag'),
                   snr_est=row.get('snr'), ext_flag=row.get('ef'), psf_flag=row.get('pf'),
                   label=label, program=row.get('program'), page=row.get('page'),
                   labelled_at=datetime.datetime.now(datetime.timezone.utc)
                   .isoformat(timespec='milliseconds'))
        rec['class'] = row.get('cls')
        for f, v in zip(zl.FEATURES, row.get('f') or ()):
            rec[f] = v
        rec = {c: ('' if rec.get(c) is None else rec.get(c)) for c in STORE_COLS}
        with self.lock:
            new = not os.path.exists(self.labels_path)
            with open(self.labels_path, 'a', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(STORE_COLS))
                if new:
                    w.writeheader()
                w.writerow(rec)
        return rec

    def model(self):
        if not os.path.exists(self.model_path):
            return None
        with open(self.model_path) as fh:
            return json.load(fh)

    def history(self):
        if not os.path.exists(self.history_path):
            return []
        with open(self.history_path, newline='') as fh:
            return list(csv.DictReader(fh))

    def retrain(self, *, extra=(), threshold=None, lam=1.0):
        """Fit the model on the store's labels; write it (+ report) and
        a history row. Returns (model or None, report or None, message)."""
        rows = self.labels(extra)
        if threshold is None:
            old = self.model()
            threshold = float(old['threshold']) if old else 0.5
        try:
            model, pred, rep = zl.train(rows, lam=lam)
        except ValueError as exc:
            return None, None, str(exc)
        with self.lock:
            text = zl.save_model(model, pred, rep, self.model_path, threshold=threshold)
            r = rep['thresholds'][threshold]
            h = dict(fitted_at=model['created'], n_labels=rep['n_labels'], n_model=rep['n_model'],
                     n_model_galaxy=rep['n_model_galaxy'],
                     n_model_not_galaxy=rep['n_model_not_galaxy'], threshold=threshold,
                     cv_balanced_accuracy=round(r['balanced_accuracy'], 4),
                     cv_galaxy_kept=round(r['galaxy_kept'], 4),
                     cv_not_galaxy_removed=round(r['not_galaxy_removed'], 4),
                     n_programs=len({x.get('program') or x['exp_label'][:5] for x in rows}),
                     n_exposures=len(rep['exposures']))
            new = not os.path.exists(self.history_path)
            with open(self.history_path, 'a', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(HISTORY_COLS))
                if new:
                    w.writeheader()
                w.writerow(h)
        return model, rep, text


def _need(rows):
    """How many more labelled extended galaxies / non-galaxies the first
    model needs."""
    ext = [r for r in rows if r.get('table') == 'extended' and r['label'] in ('galaxy', 'star', 'artifact')]
    g = sum(r['label'] == 'galaxy' for r in ext)
    return max(0, zl.MIN_PER_CLASS - g), max(0, zl.MIN_PER_CLASS - (len(ext) - g))


# ---------------------------------------------------------------------------
# Learning curve: does the model get better with more labels?
# ---------------------------------------------------------------------------

def learning_curve(rows, *, test_frac=0.3, steps=8, lam=1.0, threshold=0.5, seed=235):
    """Held-out score against the number of training labels, in the order
    they were given (labelled_at). A random `test_frac` of the labelled
    extended rows is held out (stratified); the model is refitted on the
    first n of the others for `steps` values of n. Returns a list of
    {n, n_galaxy, n_not, balanced_accuracy, galaxy_kept, not_galaxy_removed}."""
    ext = [r for r in rows if r.get('table') == 'extended' and r['label'] in ('galaxy', 'star', 'artifact')]
    ext.sort(key=lambda r: r.get('labelled_at') or '')
    y = np.array([r['label'] == 'galaxy' for r in ext], int)
    X = np.array([[zl._float(r.get(f)) for f in zl.FEATURES] for r in ext], float)
    rng = np.random.default_rng(seed)
    test = np.zeros(len(y), bool)
    for c in (0, 1):
        idx = np.flatnonzero(y == c)
        test[rng.choice(idx, int(round(test_frac * len(idx))), replace=False)] = True
    tr = np.flatnonzero(~test)
    out = []
    if (y[test] == 1).sum() < 3 or (y[test] == 0).sum() < 3:
        return out
    for n in np.unique(np.linspace(0, len(tr), steps + 1)[1:].astype(int)):
        sub = tr[:n]
        if (y[sub] == 1).sum() < 3 or (y[sub] == 0).sum() < 3:
            continue
        m = zl.fit_model(X[sub], y[sub], lam)
        r = zl._rates((zl.p_galaxy(m, X[test]) >= threshold).astype(int), y[test])
        out.append(dict(n=int(n), n_galaxy=int(y[sub].sum()), n_not=int((1 - y[sub]).sum()),
                        **{k: float(v) for k, v in r.items()}))
    return out


def plot_learning(curve, history, out_png, *, title=''):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    ax = axes[0]
    if curve:
        n = [c['n'] for c in curve]
        ax.plot(n, [c['balanced_accuracy'] for c in curve], 'o-', color='k', label='balanced accuracy')
        ax.plot(n, [c['galaxy_kept'] for c in curve], 's--', color='#57ab5a', label='galaxies kept')
        ax.plot(n, [c['not_galaxy_removed'] for c in curve], '^--', color='#e5534b',
                label='artifacts + stars removed')
        ax.legend(frameon=False, fontsize=8, loc='lower right')
    ax.set_ylim(0, 1.02)
    ax.set_xlabel('training labels (extended rows, in the order given)')
    ax.set_ylabel('fraction, on held-out labels')
    ax.set_title('learning curve (fixed held-out set)', fontsize=9)
    ax = axes[1]
    if history:
        n = [int(h['n_model']) for h in history]
        ax.plot(n, [float(h['cv_balanced_accuracy']) for h in history], 'o-', color='k',
                label='balanced accuracy')
        ax.plot(n, [float(h['cv_galaxy_kept']) for h in history], 's--', color='#57ab5a',
                label='galaxies kept')
        ax.plot(n, [float(h['cv_not_galaxy_removed']) for h in history], '^--', color='#e5534b',
                label='artifacts + stars removed')
        ax.legend(frameon=False, fontsize=8, loc='lower right')
    ax.set_ylim(0, 1.02)
    ax.set_xlabel('labelled extended rows at the refit')
    ax.set_ylabel('fraction, cross-validated')
    ax.set_title('every refit of the app (history.csv)', fontsize=9)
    if title:
        fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)


# ---------------------------------------------------------------------------
# The app
# ---------------------------------------------------------------------------

class App:
    def __init__(self, pool, store, *, extra=(), retrain_every=25, explore=0.3, batch=60,
                 pages=2, threshold=None, lam=1.0):
        self.pool, self.store, self.extra = pool, store, tuple(extra)
        self.retrain_every, self.explore, self.batch_n, self.pages = retrain_every, explore, batch, pages
        self.threshold, self.lam = threshold, lam
        self.served = {}            # key -> pool row (no png): what a click may label
        self.since_fit = 0
        self.message = ''
        self.lock = threading.Lock()

    def state(self):
        rows = self.store.labels(self.extra)
        by = {l: sum(r['label'] == l for r in rows) for l in zl.LABELS}
        m = self.store.model()
        model = None
        if m:
            cv = (m.get('cv') or {})
            ok, why = default_model_status(m)
            model = dict(created=m.get('created'), threshold=m.get('threshold'),
                         n_galaxy=m.get('n_galaxy'), n_not_galaxy=m.get('n_not_galaxy'),
                         filters=m.get('filters'), snr_min=m.get('snr_min'),
                         cv_balanced_accuracy=cv.get('balanced_accuracy'),
                         cv_galaxy_kept=cv.get('galaxy_kept'),
                         cv_not_galaxy_removed=cv.get('not_galaxy_removed'),
                         roman_phot_default=ok, roman_phot_default_why=why,
                         is_repo_store=os.path.realpath(self.store.dir) == os.path.realpath(STORE_DIR))
        ng, nn = _need(rows)
        return dict(programs=[dict(name=k, n_pages=len(v)) for k, v in self.pool.by_program.items()],
                    n_pages=len(self.pool.pages), n_labels=len(rows), by_label=by,
                    by_program={p: sum((r.get('program') or r['exp_label'][:5]) == p for r in rows)
                                for p in sorted({r.get('program') or r['exp_label'][:5] for r in rows})},
                    model=model, need_galaxy=ng, need_not_galaxy=nn, store=self.store.dir,
                    retrain_every=self.retrain_every, since_fit=self.since_fit,
                    n_history=len(self.store.history()), message=self.message,
                    features=list(zl.FEATURES))

    def next_batch(self, program=None, n=None):
        with self.lock:
            rows = self.pool.batch(n or self.batch_n, program=program or None,
                                   labelled=self.store.labelled_keys(self.extra),
                                   model=self.store.model(), explore=self.explore, pages=self.pages)
            for r in rows:
                self.served[r['key']] = {k: v for k, v in r.items() if k != 'png'}
        return rows

    def label(self, key, label):
        if label not in zl.LABELS + ('',):
            raise ValueError(f'unknown label {label!r}')
        row = self.served.get(key)
        if row is None:
            raise KeyError(key)
        self.store.append(row, label)
        with self.lock:
            self.since_fit += 1
            due = self.retrain_every and self.since_fit >= self.retrain_every
        # Before the first model, wait (quietly) until the labels allow one.
        if due and (self.store.model() is not None or _need(self.store.labels(self.extra)) == (0, 0)):
            self.retrain()

    def retrain(self):
        model, rep, text = self.store.retrain(extra=self.extra, threshold=self.threshold, lam=self.lam)
        with self.lock:
            if model is not None:
                self.since_fit = 0
                self.message = (f"refitted on {rep['n_model']} labelled extended rows: "
                                f"{zl._fmt_rates(rep['model_cv'])} (cross-validated)")
            else:
                self.message = 'not refitted yet: ' + text
        _log(self.message)
        return text

    def learning_png(self):
        out = os.path.join(self.store.dir, 'learning_curve.png')
        rows = self.store.labels(self.extra)
        plot_learning(learning_curve(rows, threshold=(self.store.model() or {}).get('threshold', 0.5)),
                      self.store.history(), out, title=f'{len(rows)} labels in {self.store.dir}')
        return out


def _serve(app, host, port):
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    from urllib.parse import parse_qs, urlparse

    class Handler(BaseHTTPRequestHandler):
        def _send(self, code, body, ctype='application/json'):
            if isinstance(body, (dict, list)):
                body = json.dumps(body, allow_nan=False, default=str).encode()
            elif isinstance(body, str):
                body = body.encode()
            self.send_response(code)
            self.send_header('Content-Type', ctype)
            self.send_header('Content-Length', str(len(body)))
            self.send_header('Cache-Control', 'no-store')
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            u = urlparse(self.path)
            q = {k: v[0] for k, v in parse_qs(u.query).items()}
            try:
                if u.path in ('/', '/index.html'):
                    return self._send(200, _page(), 'text/html; charset=utf-8')
                if u.path == '/api/state':
                    return self._send(200, _clean(app.state()))
                if u.path == '/api/batch':
                    rows = app.next_batch(q.get('program'), int(q['n']) if q.get('n') else None)
                    return self._send(200, _clean(dict(rows=rows, state=app.state())))
                if u.path == '/api/learning.png':
                    with open(app.learning_png(), 'rb') as fh:
                        return self._send(200, fh.read(), 'image/png')
                if u.path == '/api/report.txt':
                    p = os.path.splitext(app.store.model_path)[0] + '_report.txt'
                    return self._send(200, open(p).read() if os.path.exists(p) else 'no model yet',
                                      'text/plain; charset=utf-8')
            except Exception as exc:          # noqa: BLE001 - report to the page
                return self._send(500, dict(error=f'{type(exc).__name__}: {exc}'))
            return self._send(404, dict(error='not found'))

        def do_POST(self):
            u = urlparse(self.path)
            n = int(self.headers.get('Content-Length') or 0)
            try:
                body = json.loads(self.rfile.read(n) or b'{}') if n < 10_000_000 else {}
                if u.path == '/api/label':
                    items = body.get('items') or [body]
                    for it in items:
                        app.label(it['key'], it.get('label', ''))
                    return self._send(200, _clean(app.state()))
                if u.path == '/api/retrain':
                    text = app.retrain()
                    return self._send(200, _clean(dict(report=text, state=app.state())))
            except KeyError as exc:
                return self._send(400, dict(error=f'not a row of a served batch: {exc}'))
            except Exception as exc:          # noqa: BLE001
                return self._send(500, dict(error=f'{type(exc).__name__}: {exc}'))
            return self._send(404, dict(error='not found'))

        def log_message(self, fmt, *a):
            pass

    srv = ThreadingHTTPServer((host, port), Handler)
    st = app.state()
    _log(f"{st['n_pages']} zoo pages in {len(st['programs'])} program(s): "
         + ', '.join(f"{p['name']} ({p['n_pages']})" for p in st['programs']))
    _log(f"store {app.store.dir}: {st['n_labels']} labels {st['by_label']}")
    _log(f'open http://{host}:{srv.server_address[1]}/  (Ctrl-C to stop)')
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    return srv


def _clean(o):
    """NaN/inf -> None, numpy -> python, for strict JSON."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


def _page():
    rgb = zl._magma_table()
    return (_HTML.replace('__MAGMA_R__', rgb[0]).replace('__MAGMA_G__', rgb[1])
            .replace('__MAGMA_B__', rgb[2]))


_HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>roman-zoo-trainer</title>
<style>
body{margin:0;background:#111;color:#ddd;font:13px/1.4 system-ui,sans-serif}
header{position:sticky;top:0;z-index:2;background:#1b1b1b;border-bottom:1px solid #333;padding:8px 12px}
h1{font-size:15px;margin:0 0 6px 0;font-weight:600}
.row{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:4px 0}
button,select{background:#2a2a2a;color:#ddd;border:1px solid #444;border-radius:4px;padding:3px 9px;font:inherit;cursor:pointer}
button.go{background:#2f5f9a;border-color:#2f5f9a;color:#fff}
.mode-artifact.on{background:#e5534b;border-color:#e5534b;color:#fff}
.mode-star.on{background:#39c5cf;border-color:#39c5cf;color:#111}
.mode-galaxy.on{background:#57ab5a;border-color:#57ab5a;color:#111}
.mode-unsure.on{background:#d4a72c;border-color:#d4a72c;color:#111}
.mode-erase.on{background:#ddd;color:#111}
.hint{color:#999;max-width:1200px}
#status,#model{color:#bbb;font:12px monospace}
#msg{color:#d4a72c}
main{display:flex;flex-wrap:wrap;gap:4px;padding:10px 12px}
.tile{position:relative;width:120px;cursor:pointer;border:2px solid #222;border-radius:3px;background:#000}
.tile img{display:block;width:120px;height:120px;image-rendering:pixelated;filter:url(#magma)}
.tile .cap{position:absolute;left:2px;bottom:1px;font:10px monospace;color:#fff;text-shadow:0 0 2px #000}
.tile .p{position:absolute;right:2px;bottom:1px;font:10px monospace;color:#fff;text-shadow:0 0 2px #000}
.tile .why{position:absolute;right:2px;top:1px;font:9px monospace;color:#bbb;text-shadow:0 0 2px #000}
.tile .lab{position:absolute;left:2px;top:1px;font:bold 13px monospace;text-shadow:0 0 2px #000}
.tile.artifact{border-color:#e5534b}.tile.artifact .lab{color:#e5534b}
.tile.star{border-color:#39c5cf}.tile.star .lab{color:#39c5cf}
.tile.galaxy{border-color:#57ab5a}.tile.galaxy .lab{color:#57ab5a}
.tile.unsure{border-color:#d4a72c}.tile.unsure .lab{color:#d4a72c}
#info{position:fixed;right:10px;bottom:10px;background:#1b1b1bee;border:1px solid #444;border-radius:4px;padding:6px 9px;font:11px monospace;white-space:pre;display:none;z-index:3}
#curve{display:none;padding:10px 12px}#curve img{max-width:100%;background:#fff}
</style></head><body>
<svg width="0" height="0" style="position:absolute"><filter id="magma" color-interpolation-filters="sRGB">
<feComponentTransfer><feFuncR type="table" tableValues="__MAGMA_R__"/><feFuncG type="table" tableValues="__MAGMA_G__"/>
<feFuncB type="table" tableValues="__MAGMA_B__"/></feComponentTransfer></filter></svg>
<header>
<h1>roman-zoo-trainer — candidate extended sources from every program; your labels train roman-phot's artifact model</h1>
<div class="row">Program <select id="prog"></select>
 <button class="go" id="next" title="N">Next batch (N)</button>
 <button id="rest" title="Enter">Unlabelled → galaxy, next batch (Enter)</button>
 <button id="retrain">Refit now</button>
 <button id="showcurve">Learning curve</button>
 <a id="report" href="/api/report.txt" target="_blank" style="color:#6cb6ff">model report</a></div>
<div class="row">Click marks as:<span id="modes"></span></div>
<div class="row" id="status"></div>
<div class="row" id="model"></div>
<div class="row" id="msg"></div>
<div class="row hint">Keys: 1 artifact (not a real sky object) · 2 star · 3 galaxy · 4 unsure · 0 erase.
 Clicking a stamp with the label it already has erases it. Each label is saved at once.
 Corner marks: <b>?</b> = the model is unsure about it (picked to teach it most), <b>r</b> = random pick;
 bottom right = the model's P(galaxy). Stamps: native detector orientation, asinh stretch, caption = SCA and AB mag.</div>
</header>
<div id="curve"><img id="curveimg" alt="learning curve"></div>
<main id="grid"></main>
<div id="info"></div>
<script>
(function(){
const MODES=[['artifact','1 Artifact'],['star','2 Star'],['galaxy','3 Galaxy'],['unsure','4 Unsure'],['','0 Erase']];
const LETTER={artifact:'A',star:'S',galaxy:'G',unsure:'?'};
const $=id=>document.getElementById(id);
let mode='artifact', rows=[], labels={}, state=null, progSet=false;
function api(path,body){
  return fetch(path,body===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)})
    .then(r=>r.json().then(j=>{if(!r.ok) throw new Error(j.error||r.status); return j;}));
}
function pct(v){return v===null||v===undefined?'n/a':Math.round(100*v)+'%';}
function showState(s){
  state=s;
  if(!progSet){const sel=$('prog'); sel.innerHTML='<option value="">random program</option>'+
    s.programs.map(p=>'<option value="'+p.name+'">'+p.name+' ('+p.n_pages+' exposures)</option>').join('');
    const q=new URLSearchParams(location.search).get('program'); if(q) sel.value=q.padStart(5,'0'); progSet=true;}
  const b=s.by_label;
  $('status').textContent=s.n_labels+' labels in '+s.store+'  ·  galaxy '+b.galaxy+'  star '+b.star+
    '  artifact '+b.artifact+'  unsure '+b.unsure+'  ·  by program '+
    Object.entries(s.by_program).map(([k,v])=>k+':'+v).join(' ')+'  ·  pool '+s.n_pages+' zoo pages';
  const m=s.model;
  $('model').textContent=m?('model '+m.created+': '+m.n_galaxy+' galaxies / '+m.n_not_galaxy+
    ' not; cross-validated: galaxies kept '+pct(m.cv_galaxy_kept)+', artifacts+stars removed '+
    pct(m.cv_not_galaxy_removed)+', balanced accuracy '+pct(m.cv_balanced_accuracy)+
    ' · threshold '+m.threshold+' · next refit in '+Math.max(0,s.retrain_every-s.since_fit)+' labels'+
    ' · roman-phot default: '+(m.roman_phot_default?'yes':'not yet ('+m.roman_phot_default_why+')')+
    (m.is_repo_store?'':' if copied to the default store')):
    ('no model yet: needs '+s.need_galaxy+' more galaxies and '+s.need_not_galaxy+
     ' more artifacts/stars among labelled extended rows; batches are random until then');
  $('msg').textContent=s.message||'';
}
function modes(){const m=$('modes'); m.innerHTML='';
  for(const [k,txt] of MODES){const b=document.createElement('button');
    b.textContent=txt; b.className='mode-'+(k||'erase')+(k===mode?' on':''); b.onclick=()=>{mode=k;modes()}; m.appendChild(b);}}
function paint(d,r){const L=labels[r.key]||''; d.className='tile '+L; d.querySelector('.lab').textContent=LETTER[L]||'';}
function info(r){
  const l=[r.exp_label+'  (program '+r.program+', '+r.tab+' tab)','SCA '+r.sca+'  x '+r.x+'  y '+r.y+'  ra '+r.ra+'  dec '+r.dec,
    'mag '+r.mag+'  snr '+r.snr+'  class '+r.cls+(r.pf?'  psf_flag '+r.pf:'')+(r.ef?'  ext_flag '+r.ef:''),
    'picked: '+r.why+(r.p!==null?'   P(galaxy) '+r.p:'')];
  state.features.forEach((f,j)=>l.push(f.padEnd(15)+(r.f[j]===null?'—':r.f[j])));
  return l.join('\n');
}
function setLabel(items){return api('/api/label',{items:items}).then(showState).catch(e=>$('msg').textContent='SAVE FAILED: '+e.message);}
function render(){
  const g=$('grid'); g.innerHTML='';
  for(const r of rows){const d=document.createElement('div');
    d.innerHTML='<img alt="" src="data:image/png;base64,'+r.png+'"><span class="lab"></span>'+
      '<span class="cap">'+String(r.sca).padStart(2,'0')+(r.mag!==null?' '+r.mag.toFixed(1):'')+'</span>'+
      '<span class="why">'+(r.why==='uncertain'?'?':'r')+'</span><span class="p">'+(r.p!==null?r.p.toFixed(2):'')+'</span>';
    paint(d,r);
    d.onclick=()=>{const cur=labels[r.key]||'', nxt=(mode===''||cur===mode)?'':mode;
      labels[r.key]=nxt; paint(d,r); setLabel([{key:r.key,label:nxt}]);};
    d.onmouseenter=()=>{$('info').textContent=info(r);$('info').style.display='block'};
    d.onmouseleave=()=>{$('info').style.display='none'};
    g.appendChild(d);}
  if(!rows.length) g.textContent='No unlabelled candidates left here (or no zoo pages).';
}
function next(){$('msg').textContent='loading…';
  api('/api/batch?program='+encodeURIComponent($('prog').value)).then(j=>{rows=j.rows; labels={}; showState(j.state); render(); scrollTo(0,0);})
    .catch(e=>$('msg').textContent='ERROR: '+e.message);}
function rest(){const items=rows.filter(r=>!labels[r.key]).map(r=>({key:r.key,label:'galaxy'}));
  (items.length?setLabel(items):Promise.resolve()).then(next);}
$('next').onclick=next; $('rest').onclick=rest; $('prog').onchange=next;
$('retrain').onclick=()=>{$('msg').textContent='refitting…'; api('/api/retrain',{}).then(j=>showState(j.state))
  .catch(e=>$('msg').textContent='ERROR: '+e.message);};
$('showcurve').onclick=()=>{const c=$('curve'); const on=c.style.display!=='block'; c.style.display=on?'block':'none';
  if(on) $('curveimg').src='/api/learning.png?t='+Date.now();};
document.addEventListener('keydown',e=>{if(e.target.tagName==='SELECT') return;
  const k={'1':'artifact','2':'star','3':'galaxy','4':'unsure','0':''}[e.key];
  if(k!==undefined){mode=k;modes();}
  else if(e.key==='n'||e.key==='N') next();
  else if(e.key==='Enter'){e.preventDefault(); rest();}});
modes(); api('/api/state').then(s=>{showState(s); next();});
})();
</script></body></html>
'''


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _build_parser():
    ap = argparse.ArgumentParser(prog='roman-zoo-trainer', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('serve', help='The labelling app over every zoo page under the roots')
    s.add_argument('roots', nargs='*', default=None,
                   help='roman-phot output root(s), program folders or *_zoo.html pages '
                        '(default: config.ini output_root, as roman-phot)')
    s.add_argument('--program', default=None,
                   help='Start on this program (the app can switch; default: random program)')
    s.add_argument('--port', type=int, default=8235)
    s.add_argument('--host', default='127.0.0.1',
                   help='Address to listen on (default 127.0.0.1: this machine only; tunnel the '
                        'port, ssh -L 8235:localhost:8235, to label from a laptop)')
    s.add_argument('--batch', type=int, default=60, help='Stamps per batch (default 60)')
    s.add_argument('--retrain-every', type=int, default=25,
                   help='Refit the model after this many new labels (default 25; 0 = only '
                        'with the Refit button)')
    s.add_argument('--explore', type=float, default=0.3,
                   help='Share of each batch picked at random once there is a model; the rest '
                        'are the ones it is least sure about (default 0.3)')
    s.add_argument('--pages-per-batch', type=int, default=2,
                   help='Zoo pages (exposures) a batch is drawn from (default 2)')
    s.add_argument('--tables', default='extended',
                   help="Which catalog rows are candidates, comma list of extended / artifact / "
                        "point (default extended: the rows the model acts on and learns from)")
    s.add_argument('--seed', type=int, default=None, help='Random seed for the picks')
    for p in (s, sub.add_parser('train', help='Refit the model from the store; report + '
                                'learning curve')):
        p.add_argument('--store', default=STORE_DIR,
                       help='Label/model folder (default: ~/.roman-mast-tools/zoo or $ROMAN_ZOO_STORE, '
                            'which roman-phot reads by default)')
        p.add_argument('--labels', action='append', default=[], metavar='PATH',
                       help='Also learn from these label CSVs / folders (e.g. per-exposure '
                            '*_zoo_labels.csv saved from roman-phot pages); repeatable')
        p.add_argument('--threshold', type=float, default=None,
                       help='P(galaxy) below which roman-phot doubts an extended row (default: '
                            'the current model\'s, else 0.5)')
        p.add_argument('--lam', type=float, default=1.0, help='L2 regularization (default 1)')
    return ap


@roman_cmdlog.logged('roman-zoo-trainer')
def main(argv=None):
    args = _build_parser().parse_args(argv)
    store = Store(args.store)
    if args.cmd == 'train':
        model, rep, text = store.retrain(extra=args.labels, threshold=args.threshold, lam=args.lam)
        if model is None:
            _log(f'ERROR: {text}')
            return 1
        print(text)
        rows = store.labels(args.labels)
        curve = learning_curve(rows, threshold=model['threshold'], lam=args.lam)
        out = os.path.join(store.dir, 'learning_curve.png')
        plot_learning(curve, store.history(), out, title=f'{len(rows)} labels in {store.dir}')
        with open(os.path.join(store.dir, 'learning_curve.json'), 'w') as fh:
            json.dump(curve, fh, indent=1)
        for c in curve:
            print(f"  {c['n']:5d} training labels ({c['n_galaxy']} galaxies, {c['n_not']} not): "
                  f"held-out {zl._fmt_rates(c)}")
        _log(f'model -> {store.model_path} (roman-phot reads it by default if this is the default store); '
             f'learning curve -> {out}')
        return 0
    roots = args.roots
    if not roots:
        from roman_phot import load_config
        roots = [load_config(quiet=True)]
    pool = Pool(roots, tables=tuple(t.strip() for t in args.tables.split(',') if t.strip()),
                cache=max(2, args.pages_per_batch), seed=args.seed)
    if not pool.pages:
        _log(f'ERROR: no *_zoo.html pages under {roots} (roman-phot writes them unless --no-zoo-html)')
        return 1
    if args.program and _norm_program(args.program) not in pool.by_program:
        _log(f'WARNING: no zoo pages of program {args.program}; have {list(pool.by_program)}')
    app = App(pool, store, extra=args.labels, retrain_every=args.retrain_every,
              explore=args.explore, batch=args.batch, pages=args.pages_per_batch,
              threshold=args.threshold, lam=args.lam)
    if args.program:
        _log(f'start on program {_norm_program(args.program)}: '
             f'http://{args.host}:{args.port}/?program={_norm_program(args.program)}')
    _serve(app, args.host, args.port)
    return 0


if __name__ == '__main__':
    sys.exit(main())
