"""roman_ssc_ice: synthetic spec.asdf files with a known ice change.

The fake files follow the SSC layout (roman/data/<exp>_wfiNN_prism_cal/{obj_id:
record}, records with spec2d / mask / wav / flux / err). Every star's 2-D
cutout = its SED x the thin-film transmission at the epoch's ice thickness x a
Gaussian profile, plus noise and a few cosmic rays. The test checks that the
ratio to the reference epoch and the film fit give back the thickness change.
"""

import numpy as np
import pytest

asdf = pytest.importorskip("asdf")

import roman_ssc_ice as rsi  # noqa: E402

COAT = (1.87, 154.0)
D0 = 600.0


def _write(path, visit_id, exp, d_ice, rng, scas=(1, 10), n_star=25, gray=1.0):
    nrow, ncol = 182, 9
    wav = np.linspace(8116.0, 20078.0, nrow)
    lam = wav / 1e4
    T = rsi.film_T(lam, COAT, np.array([d_ice]))[0]
    prof = np.exp(-0.5 * ((np.arange(ncol) - 4.0) / 1.2) ** 2)
    prof /= prof.sum()
    data = {}
    for sca in scas:
        grp = {}
        srng = np.random.default_rng(sca)            # same stars every epoch
        for k in range(n_star):
            oid = int(1_000_000 * sca + k)
            temp = srng.uniform(3500, 9000)
            sed = (lam ** -3) / (np.exp(1.4388 / (lam * temp / 1e4)) - 1)
            sed = sed / np.median(sed)
            amp = srng.uniform(200, 2000)
            band = np.exp(-0.5 * ((lam - 1.3) / 0.35) ** 4)     # prism throughput
            f1 = amp * sed * band * T * gray
            img = f1[:, None] * prof[None, :]
            img = img + rng.normal(0, 0.2 + 0.003 * np.sqrt(np.abs(img)) * 10, img.shape)
            mask = np.ones_like(img, bool)
            for _ in range(3):                          # cosmic rays, unmasked
                img[rng.integers(0, nrow), rng.integers(0, ncol)] += 500
            mask[rng.integers(0, nrow, 4), rng.integers(0, ncol, 4)] = False
            resp = 1e-3 * (1 + lam)
            grp[oid] = dict(obj_id=oid, spec2d=img, mask=mask, wav=wav,
                            flux=img.sum(1) * resp, err=np.full(nrow, 0.1), dq=np.ones(nrow),
                            xb0=100 + 30 * k, xb1=110 + 30 * k, yb0=500, yb1=700,
                            mag=[18.0 - np.log10(amp)], filt=["F158"], status=1)
        data[f"r{visit_id}_{exp:04d}_wfi{sca:02d}_prism_cal"] = grp
    af = asdf.AsdfFile({"roman": {"meta": {"calspectra_created_date": "test"},
                                  "products": {}, "data": data}})
    af.write_to(str(path))


@pytest.fixture(scope="module")
def spec_dir(tmp_path_factory):
    d = tmp_path_factory.mktemp("spec")
    rng = np.random.default_rng(0)
    epochs = [("0104201002001001001", 0.0), ("0104202002001001001", 40.0),
              ("0104204002001001001", 100.0)]
    for vid, dd in epochs:
        sub = d / "set"
        sub.mkdir(exist_ok=True)
        _write(sub / f"r{vid}_0001_spec.asdf", vid, 1, D0 + dd, rng,
               gray=1.0 - 0.0002 * dd)
    return d


def test_file_info():
    i = rsi.file_info("/x/CAR-192.1/r0104201001001001001_0001_spec.asdf")
    assert (i["program"], i["execution_plan"], i["pass"], i["exposure"]) == (1042, 1, 1, 1)
    assert i["dataset"] == "CAR-192.1"


def test_film_model_flat_without_change():
    lam = np.linspace(0.8, 1.8, 50)
    T = rsi.film_T(lam, COAT, np.array([D0, D0]))
    win = (lam > 1.2) & (lam < 1.7)
    assert np.allclose(rsi.model_ratio(T, 0, 1, win), 1.0)


def test_recovers_ice_change(spec_dir, tmp_path):
    out = tmp_path / "out"
    rsi.main([str(spec_dir), "--out-dir", str(out), "--d-ref", str(D0)])
    import csv
    rows = list(csv.DictReader(open(out / "ssc_ice_fit.csv")))
    allsca = {r["epoch"]: float(r["dd_nm"]) for r in rows if r["det"] == "0"}
    assert allsca["EP2 P2"] == pytest.approx(40.0, abs=6)
    assert allsca["EP4 P2"] == pytest.approx(100.0, abs=6)
    ep = list(csv.DictReader(open(out / "ssc_ice_epochs.csv")))
    assert [e["epoch"] for e in ep] == ["EP1 P2", "EP2 P2", "EP4 P2"]
    assert int(ep[1]["n_matched"]) == 50
    f0 = [r for r in rows if r["det"] == "0"][0]
    assert float(f0["chi2_film"]) < 0.1 * float(f0["chi2_flat"])
    for name in ("money", "heatmap", "vs_time", "focal_plane", "stars"):
        assert (out / "plots" / f"ssc_ice_{name}_P2.png").exists()


def test_fitted_dref_and_null(spec_dir, tmp_path):
    """d_ref free: Δd still close; and a file compared with itself is flat."""
    out = tmp_path / "out2"
    rsi.main([str(spec_dir), "--out-dir", str(out)])
    import csv
    rows = list(csv.DictReader(open(out / "ssc_ice_fit.csv")))
    r = {x["epoch"]: x for x in rows if x["det"] == "0"}
    assert float(r["EP4 P2"]["dd_nm"]) == pytest.approx(100.0, abs=25)
    rat = [x for x in csv.DictReader(open(out / "ssc_ice_ratios.csv"))
           if x["epoch"] == "EP1 P2" and x["det"] == "0" and x["ratio"] not in ("", "nan")]
    assert np.allclose([float(x["ratio"]) for x in rat], 1.0)


def test_times_and_rate(spec_dir, tmp_path):
    """--times (a roman-mast CSV) gives days since the reference and a rate:
    +40 nm at day 4 and +100 nm at day 10 -> 10 nm/day."""
    t = tmp_path / "times.csv"
    t.write_text("visit_id,exposure,exposure_start_time\n"
                 "0104201002001001001,1,2026-10-27T00:00:00\n"
                 "0104202002001001001,1,2026-10-31T00:00:00\n"
                 "0104204002001001001,1,2026-11-06T00:00:00\n")
    out = tmp_path / "out3"
    rsi.main([str(spec_dir), "--out-dir", str(out), "--d-ref", str(D0), "--times", str(t)])
    import csv
    rows = [r for r in csv.DictReader(open(out / "ssc_ice_fit.csv")) if r["det"] == "0"]
    assert [float(r["dt_days"]) for r in rows] == pytest.approx([4.0, 10.0])
    assert float(rows[0]["rate_nm_day"]) == pytest.approx(10.0, abs=0.3)
