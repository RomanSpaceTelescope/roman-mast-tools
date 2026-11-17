"""Loader for the Roman WFI flux-scale correction table (wfi_zp_correction_2026-11-06.ecsv).

No dependencies beyond the Python standard library (numpy is used if you pass arrays).

    import wfi_zp
    zp = wfi_zp.load()                         # table next to this file, or load('path.ecsv')
    zp.k('F158', 7)                            # flux factor  -> multiply fluxes / MJy/sr images
    zp.dmag('F158', 'WFI07')                   # mag offset   -> add to AB magnitudes
    zp.correct_flux(flux, 'F158', 7)
    zp.correct_mag(mag_ab, filters, scas)      # arrays OK (per-row filter and SCA)
    zp.check_crds('F158', 7, flat='roman_wfi_flat_0255.asdf', photom='roman_wfi_photom_0073.asdf')

Command line:  python wfi_zp.py F158 7
"""
import math
import os
import re
import shlex
import sys
import warnings

DEFAULT_TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             'wfi_zp_correction_2026-11-06.ecsv')
_FLOAT = {'k', 'dmag', 'k_err', 'k_model', 'check_before', 'check_after'}
_INT = {'sca', 'n_wd', 'n_det', 'n_check'}


def _sca(detector):
    """7, '7', 'WFI07', 'wfi07' -> 7."""
    if isinstance(detector, str):
        m = re.search(r'(\d+)\s*$', detector)
        if not m:
            raise ValueError(f'cannot read an SCA number from {detector!r}')
        detector = m.group(1)
    n = int(detector)
    if not 1 <= n <= 18:
        raise ValueError(f'SCA must be 1-18, got {n}')
    return n


def _filter(name):
    """'f158', 'F158' -> 'F158'."""
    return str(name).strip().upper()


class ZPCorrection:
    def __init__(self, path=DEFAULT_TABLE):
        self.path = path
        self.rows = {}
        header = None
        with open(path) as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                vals = shlex.split(line)          # ECSV body: space separated, quoted if needed
                if header is None:
                    header = vals
                    continue
                r = dict(zip(header, vals))
                for c in r:
                    if c in _FLOAT:
                        r[c] = float(r[c])
                    elif c in _INT:
                        r[c] = int(r[c])
                self.rows[(r['filter'], r['sca'])] = r

    def row(self, filter_name, detector):
        key = (_filter(filter_name), _sca(detector))
        try:
            return self.rows[key]
        except KeyError:
            raise KeyError(f'no correction for filter {key[0]} SCA {key[1]}') from None

    def k(self, filter_name, detector):
        return self.row(filter_name, detector)['k']

    def dmag(self, filter_name, detector):
        return self.row(filter_name, detector)['dmag']

    def k_err(self, filter_name, detector):
        return self.row(filter_name, detector)['k_err']

    def _per_element(self, col, filters, detectors):
        """Scalar if one filter and one SCA are given, else a numpy array (broadcast)."""
        if isinstance(filters, str) and (isinstance(detectors, (str, int)) or getattr(detectors, 'ndim', 1) == 0):
            return self.row(filters, detectors)[col]
        import numpy as np
        f, d = np.broadcast_arrays(np.asarray(filters), np.asarray(detectors))
        return np.array([self.row(a, b)[col] for a, b in zip(f.ravel(), d.ravel())]).reshape(f.shape)

    def correct_flux(self, flux, filters, detectors):
        """flux * k. Works for scalars, arrays and images (one filter+SCA)."""
        return flux * self._per_element('k', filters, detectors)

    def correct_mag(self, mag_ab, filters, detectors):
        """mag_AB + dmag."""
        return mag_ab + self._per_element('dmag', filters, detectors)

    def check_crds(self, filter_name, detector, flat=None, photom=None, strict=False):
        """Warn (or raise) if your data used other CRDS flat/photom files than the table was made for."""
        r = self.row(filter_name, detector)
        bad = [f'{name}: data {os.path.basename(got)} != table {r[col]}'
               for name, got, col in (('flat', flat, 'flat_file'), ('photom', photom, 'photom_file'))
               if got and os.path.basename(got) != r[col]]
        if bad:
            msg = f'{_filter(filter_name)} SCA {_sca(detector)}: ' + '; '.join(bad)
            if strict:
                raise ValueError(msg)
            warnings.warn(msg + ' (correction may not apply)')
        return not bad


def load(path=None):
    return ZPCorrection(path or DEFAULT_TABLE)


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit('usage: python wfi_zp.py FILTER SCA')
    r = load().row(sys.argv[1], sys.argv[2])
    print(f"{r['filter']} SCA {r['sca']}: k = {r['k']:.5f} +- {r['k_err']:.5f}   "
          f"dmag = {r['dmag']:+.4f} mag   ({r['n_wd']} WDs, {r['n_det']} detections)\n"
          f"  valid for {r['flat_file']} + {r['photom_file']}")
