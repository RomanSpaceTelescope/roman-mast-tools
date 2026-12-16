"""Pixel Clarity colour settings (`format: pixel-clarity-color` JSON), for
`roman-zoom --color-json` and `roman-hips --color-json`.

Pixel Clarity (a VS Code image viewer) opens roman-hips folders in RGB mode,
lets you set limits, stretch, contrast, bias and a colour per filter, and
exports those settings as JSON ("Export colour settings"). This module reads
that file and applies it to float pixels exactly as the file's own
`pipeline` text says, so a roman-zoom pyramid or a colour HiPS made from the
mosaics looks like what was on screen in Pixel Clarity:

    per channel k (one filter):
        value = sum over inputs of (gain * pixel + offset)
        x     = clip((value - lo) / (hi - lo), 0, 1)
        y     = interp(x, linspace(0, 1, len(curve)), curve)
                (curve = stretch, then contrast/bias, then invert, tabulated
                by Pixel Clarity; rebuilt from those when a file has none)
    per output component c in (red, green, blue):
        c   = clip(sum over channels of mix_k[c] * y_k, 0, 1)
        out = floor(255 c + 0.5)
    look (saturation boost on the 8-bit values), when the file has one:
        c = out / 255;  Y = 0.2126 r + 0.7152 g + 0.0722 b
        t = clip((Y - floor) / 0.15, 0, 1);  s = 1 + (saturation - 1) t²(3 - 2t)
        d = s (c - Y);  k = the largest k <= 1 keeping Y + k d in [0, 1]
        out = floor(255 (Y + k d) + 0.5)
    blank: with requireAll (the default), a pixel missing (NaN) in any
    channel has no colour; without it, only pixels missing in every channel,
    and a missing channel adds nothing.

Each channel's `inputs[].file` is the folder Pixel Clarity opened (a
roman-hips folder, `<mosaic label>_hips`); `match_inputs` finds the
roman-mosaic / roman-hips folder for each one by that label, or by the
channel's filter.
"""

from __future__ import annotations

import json
import os
import re

import numpy as np

from roman_mast import _log

FORMAT = 'pixel-clarity-color'
VERSIONS = (1, 2)
LUMA = (0.2126, 0.7152, 0.0722)     # Rec. 709, as the file's look.formula
LOOK_RAMP = 0.15                    # look: saturation ramps in over Y floor .. floor + 0.15
RGB = ('red', 'green', 'blue')


def _stretch(x, st):
    """Pixel Clarity's named stretch on x in [0, 1] (only needed for a file
    without `curve`; the ones whose formula the file spells out)."""
    name = (st or {}).get('name', 'linear')
    if name == 'linear':
        return x
    if name == 'log':
        a = float(st.get('exp', 1000.0))
        return np.log10(a * x + 1.0) / np.log10(a)
    if name == 'sqrt':
        return np.sqrt(x)
    if name == 'squared':
        return x * x
    raise ValueError(f"stretch {name!r} ({st.get('formula', '?')}) is not "
                     f"known here and the file has no 'curve': export it "
                     f"again from Pixel Clarity (version 2 files carry the "
                     f"curve)")


def curve_from_params(ch, n=1024) -> np.ndarray:
    """The channel's curve rebuilt from stretch, contrast, bias and invert
    (pipeline steps 3-5) on `n` points of x in [0, 1]."""
    x = np.linspace(0.0, 1.0, n)
    y = _stretch(x, ch.get('stretch'))
    y = np.clip((y - float(ch.get('bias', 0.5))) * float(ch.get('contrast', 1.0))
                + 0.5, 0.0, 1.0)
    if ch.get('invert'):
        y = 1.0 - y
    return y


class Channel:
    """One Pixel Clarity channel: a filter, its limits and curve, and how
    much of it goes into red, green and blue (`mix`)."""

    def __init__(self, d, k):
        self.raw = d
        self.color = str(d.get('color', f'channel {k}'))
        self.filter = str(d.get('filter', '') or '')
        try:
            self.lo, self.hi = float(d['lo']), float(d['hi'])
        except (KeyError, TypeError, ValueError):
            raise ValueError(f"channel {k} ({self.color}): no lo / hi") from None
        if not self.hi != self.lo:
            raise ValueError(f"channel {k} ({self.color}): lo == hi = {self.lo}")
        mix = d.get('mix')
        if mix is None or len(mix) != 3:
            raise ValueError(f"channel {k} ({self.color}): mix must be 3 "
                             f"numbers (red, green, blue), got {mix!r}")
        self.mix = np.asarray(mix, np.float64)
        self.inputs = []
        for inp in d.get('inputs') or []:
            self.inputs.append(dict(file=str(inp.get('file', '')),
                                    array=str(inp.get('array', '')),
                                    gain=float(inp.get('gain', 1.0)),
                                    offset=float(inp.get('offset', 0.0))))
        if not self.inputs:
            raise ValueError(f"channel {k} ({self.color}): no inputs")
        rebuilt = None
        try:
            rebuilt = curve_from_params(d)
        except ValueError:
            if 'curve' not in d:
                raise
        if 'curve' in d:
            self.curve = np.asarray(d['curve'], np.float64)
            if self.curve.ndim != 1 or self.curve.size < 2:
                raise ValueError(f"channel {k} ({self.color}): bad curve")
            # Sanity check that we read the file the way Pixel Clarity
            # wrote it: the tabulated curve should be its own parameters.
            if rebuilt is not None:
                ref = curve_from_params(d, self.curve.size)
                self.curve_dev = float(np.max(np.abs(ref - self.curve)))
                if self.curve_dev > 2e-3:
                    _log(f"pixel-clarity: {self.color} curve differs from its "
                         f"stretch/contrast/bias by up to {self.curve_dev:.3g}; "
                         f"using the curve")
        else:
            self.curve = rebuilt
        self.stretch_name = (d.get('stretch') or {}).get('name', '?')

    def y(self, value):
        """Curve output (float64) for channel values; NaN stays NaN."""
        v = np.asarray(value, np.float64)
        x = np.clip((v - self.lo) / (self.hi - self.lo), 0.0, 1.0)
        y = np.interp(x, np.linspace(0.0, 1.0, self.curve.size), self.curve)
        y[~np.isfinite(v)] = np.nan
        return y

    def value(self, pixels):
        """sum over inputs of gain * pixel + offset (`pixels`: one array per
        input, same order as `inputs`)."""
        out = None
        for inp, p in zip(self.inputs, pixels):
            v = inp['gain'] * np.asarray(p, np.float64) + inp['offset']
            out = v if out is None else out + v
        return out

    def describe(self) -> str:
        names = '+'.join(input_label(i) for i in self.inputs)
        mix = ' '.join(f'{m:g}' for m in self.mix)
        return (f"{self.color:>7s} {self.filter or '?':5s} {names}  "
                f"[{self.lo:.4g}, {self.hi:.4g}] {self.stretch_name}  "
                f"mix RGB = {mix}")


class ColorScheme:
    """A Pixel Clarity colour-settings file (see the module doc)."""

    def __init__(self, d, path=None):
        if d.get('format') != FORMAT:
            raise ValueError(f"{path or 'colour settings'}: format is "
                             f"{d.get('format')!r}, not {FORMAT!r} (export the "
                             f"colour settings from Pixel Clarity)")
        ver = d.get('version')
        if ver not in VERSIONS:
            _log(f"pixel-clarity: file version {ver!r} (this reader knows "
                 f"{VERSIONS}); reading it as version {VERSIONS[-1]}")
        self.raw = d
        self.path = path
        self.name = (os.path.splitext(os.path.basename(path))[0]
                     if path else 'pixel_clarity')
        self.channels = [Channel(c, k) for k, c in enumerate(d.get('channels') or [])]
        if not self.channels:
            raise ValueError(f"{path}: no channels")
        look = d.get('look')
        self.look = None
        if look:
            self.look = dict(saturation=float(look.get('saturation', 1.0)),
                             floor=float(look.get('floor', 0.0)))
        self.require_all = bool(d.get('requireAll', True))
        self.mosaic = d.get('mosaic') or {}
        for key, ok in (('fluxCalibrated', (False, None)),
                        ('sky', ('off', None))):
            if self.mosaic.get(key) not in ok:
                _log(f"pixel-clarity: mosaic.{key} = {self.mosaic.get(key)!r} "
                     f"in Pixel Clarity is not reproduced here: pixels are "
                     f"the mosaics' own values (as with {key} = {ok[0]!r})")

    @classmethod
    def load(cls, path):
        with open(os.path.expanduser(path)) as f:
            return cls(json.load(f), path=os.path.abspath(os.path.expanduser(path)))

    def describe(self) -> str:
        lines = [f"Pixel Clarity colour: {os.path.basename(self.path or '?')} "
                 f"({len(self.channels)} channels"
                 + (f", look saturation {self.look['saturation']:g} floor "
                    f"{self.look['floor']:g}" if self.look else '')
                 + (', blank unless every channel has data' if self.require_all
                    else '') + ')']
        lines += ['  ' + c.describe() for c in self.channels]
        return '\n'.join(lines)

    # -- pixels ---------------------------------------------------------

    def render(self, pixels, usm=None):
        """RGB uint8 (..., 3) and the "has colour" mask for `pixels` = one
        list per channel of one float array per input (all the same
        shape). Pixel Clarity's pipeline, step for step (module doc)."""
        ys = [ch.y(ch.value(p)) for ch, p in zip(self.channels, pixels)]
        have = [np.isfinite(y) for y in ys]
        ok = (np.logical_and.reduce(have) if self.require_all
              else np.logical_or.reduce(have))
        acc = np.zeros(ys[0].shape + (3,), np.float64)
        for ch, y in zip(self.channels, ys):
            y = np.where(np.isfinite(y), y, 0.0)
            for c in range(3):
                if ch.mix[c] != 0.0:
                    acc[..., c] += ch.mix[c] * y
        if usm is not None:
            # unsharp mask on the display luminance (as roman-mosaic 1084
            # colour products): Y2 = Y + amount (Y - blur(Y, sigma)), colour
            # ratios kept; `pixels` must carry >= 6 sigma of margin.
            from scipy.ndimage import gaussian_filter
            sig, amt = usm
            Y = np.clip(acc, 0.0, 1.0) @ np.asarray(LUMA)
            Y2 = np.clip(Y + amt * (Y - gaussian_filter(Y, sig)), 0.0, None)
            acc = acc * (Y2 / np.maximum(Y, 1e-6))[..., None]
        out = np.floor(255.0 * np.clip(acc, 0.0, 1.0) + 0.5)
        if self.look is not None:
            out = apply_look(out, **self.look)
        out = out.astype(np.uint8)
        out[~ok] = 0
        return out, ok


def apply_look(out, saturation, floor):
    """The file's `look` on 8-bit values `out` (float array (..., 3) of
    0-255): luminance-gated saturation boost, kept inside [0, 1] by
    shrinking toward the gray of the same luminance. Returns 0-255 floats
    (whole numbers)."""
    c = out / 255.0
    Y = c @ np.asarray(LUMA)
    t = np.clip((Y - floor) / LOOK_RAMP, 0.0, 1.0)
    s = 1.0 + (saturation - 1.0) * t * t * (3.0 - 2.0 * t)
    Y3 = Y[..., None]
    d = s[..., None] * (c - Y3)
    with np.errstate(divide='ignore', invalid='ignore'):
        room = np.where(d > 0, (1.0 - Y3) / d, np.where(d < 0, -Y3 / d, np.inf))
    k = np.minimum(1.0, room.min(axis=-1))[..., None]
    return np.floor(255.0 * np.clip(Y3 + k * d, 0.0, 1.0) + 0.5)


# ---------------------------------------------------------------------------
# Which folder is each input?
# ---------------------------------------------------------------------------

def input_label(inp) -> str:
    """Mosaic label of one input: its `file` (the folder Pixel Clarity
    opened) without a trailing `_hips`, else the first word of `array`."""
    f = os.path.basename(str(inp.get('file', '')).rstrip('/\\'))
    if f:
        return re.sub(r'_hips$', '', f)
    return str(inp.get('array', '')).split(' ')[0]


def _norm_filter(f) -> str:
    return str(f or '').strip().upper()


def match_inputs(scheme, candidates):
    """For each channel, the candidate that is each of its inputs.

    `candidates`: list of (keys, filter, obj), `keys` = the names the folder
    goes by (mosaic label, folder name, HiPS name). An input matches the
    candidate whose keys hold its label (`input_label`), or, failing that,
    the only candidate of the channel's filter. Returns one list of objs per
    channel (same order as `inputs`); raises ValueError naming what is
    missing."""
    out, missing, used = [], [], set()
    for ch in scheme.channels:
        objs = []
        for inp in ch.inputs:
            want = input_label(inp)
            hits = [c for c in candidates
                    if want in c[0] or inp.get('file') in c[0]]
            how = 'name'
            if len(hits) != 1 and ch.filter:
                by_f = [c for c in candidates
                        if _norm_filter(c[1]) == _norm_filter(ch.filter)]
                if len(by_f) == 1 and not hits:
                    hits, how = by_f, f'filter {ch.filter}'
            if len(hits) != 1:
                missing.append(f"{ch.color} {ch.filter or ''} {want!r}"
                               + (f" (several: {', '.join(sorted(c[0][0] for c in hits))})"
                                  if hits else ''))
                objs.append(None)
                continue
            if how != 'name':
                _log(f"pixel-clarity: {ch.color}: no folder named {want!r}; "
                     f"using the {how} one, {hits[0][0][0]}")
            used.add(id(hits[0][2]))
            objs.append(hits[0][2])
        out.append(objs)
    if missing:
        have = ', '.join(f"{c[0][0]} ({c[1]})" for c in candidates) or 'none'
        raise ValueError("no unique folder for: " + '; '.join(missing)
                         + f". Folders given: {have}")
    extra = [c[0][0] for c in candidates if id(c[2]) not in used]
    if extra:
        _log(f"pixel-clarity: not in the colour settings, ignored: "
             f"{', '.join(extra)}")
    return out


def is_mosaic_dir(p) -> bool:
    """A roman-mosaic folder with full-resolution tiles (tiles/*.fits[.fz];
    a roman-zoom `_zoom/tiles/` of JPEGs is not one)."""
    import glob
    t = os.path.join(p, 'tiles')
    return os.path.isdir(t) and bool(glob.glob(os.path.join(t, '*.fits'))
                                     or glob.glob(os.path.join(t, '*.fits.fz')))


def subdirs_or_self(paths, is_wanted):
    """Expand `paths`: a folder that `is_wanted` is kept, any other folder
    is replaced by its immediate sub-folders that are (sorted)."""
    out = []
    for p in paths:
        p = os.path.abspath(os.path.expanduser(p)).rstrip(os.sep)
        if is_wanted(p):
            out.append(p)
            continue
        if not os.path.isdir(p):
            raise FileNotFoundError(f"{p}: no such folder")
        subs = [os.path.join(p, d) for d in sorted(os.listdir(p))
                if is_wanted(os.path.join(p, d))]
        if not subs:
            raise ValueError(f"{p}: neither a mosaic / HiPS folder nor a "
                             f"folder holding some")
        out += subs
    seen, uniq = set(), []
    for p in out:
        if p not in seen:
            seen.add(p)
            uniq.append(p)
    return uniq


def default_name(scheme, filters) -> str:
    """'<json name>_<filters>' e.g. mosaic_color_f184-f158-f129-f087."""
    fl = '-'.join(f.lower() for f in filters if f) or 'color'
    return f"{scheme.name}_{fl}"
