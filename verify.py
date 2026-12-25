#!/usr/bin/env python3
"""Pure-stdlib verifier and 14/14 fail-closed tamper suite for PC-000755."""

import copy
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

B0 = 0.12
DX = 0.125
DT = 0.04
NX = 128
NY = 64
MI_ME = 25
AMP = 0.12 * B0
KX = 2.0 * math.pi / (NX * DX)
KY = 2.0 * math.pi / (NY * DX)
EB0_ANALYTIC = 0.5 * B0 * B0 + 1.5 * AMP * AMP
EB_WAVE_ANALYTIC = 1.5 * AMP * AMP
EE_UNPROJ_ANALYTIC = 0.5 * B0 * B0 * 3.0 * AMP * AMP
HELMHOLTZ_RET = sum(1.0 / (1.0 + (l * KY / KX) ** 2) for l in (1, 2, 3)) / 3.0
EE0_ANALYTIC = EE_UNPROJ_ANALYTIC * HELMHOLTZ_RET
EXPECTED_SOLVE_MD5 = "09cf10e29988011193c770e57b33f8a9"


def ms(xs: List[float]) -> Tuple[float, float]:
    n = len(xs)
    m = sum(xs) / n
    v = sum((x - m) ** 2 for x in xs) / (n - 1) if n > 1 else 0.0
    return m, math.sqrt(v / n)


def ols_slope(ts: List[float], ys: List[float]) -> float:
    mt = sum(ts) / len(ts)
    my = sum(ys) / len(ys)
    return sum((t - mt) * (y - my) for t, y in zip(ts, ys)) / sum(
        (t - mt) ** 2 for t in ts
    )


def k19(beta_i: float, tau: float) -> float:
    return 35.0 / (1.0 + (beta_i / 15.0) ** (-1.4) * math.exp(-0.1 / tau))


def verify_data_manifest(manifest: dict, data_dir: Path) -> Tuple[str, str]:
    assert manifest.get("schema") == "pc-data-manifest-v1", "bad data manifest schema"
    assert manifest.get("problem_id") == "PC-000755", "bad data manifest problem_id"
    files = manifest["files"]
    expected = {
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
    }
    assert set(files.keys()) == expected, f"unexpected data files: {set(files.keys())}"
    tot_gz = tot_raw = 0
    solve_md5 = ""
    solve_fixed_sha = ""
    for name in sorted(expected):
        meta = files[name]
        p = data_dir / name
        assert p.is_file(), f"missing {name}"
        gb = p.read_bytes()
        assert len(gb) == meta["gz_bytes"], f"gz_bytes mismatch for {name}"
        assert hashlib.sha256(gb).hexdigest() == meta["gz_sha256"], (
            f"gz_sha256 mismatch for {name}"
        )
        rb = gzip.decompress(gb)
        assert len(rb) == meta["raw_bytes"], f"raw_bytes mismatch for {name}"
        rsha = hashlib.sha256(rb).hexdigest()
        assert rsha == meta["raw_sha256"], f"raw_sha256 mismatch for {name}"
        tot_gz += len(gb)
        tot_raw += len(rb)
        if name == "solve.cpp.gz":
            solve_md5 = hashlib.md5(rb).hexdigest()
            assert solve_md5 == EXPECTED_SOLVE_MD5, f"unexpected solve.cpp md5: {solve_md5}"
        elif name == "solve_fixed.cpp.gz":
            solve_fixed_sha = rsha
            txt = rb.decode("utf-8")
            for token in ("waveFields", "lorentzBoost", "work_exact", "work_epar", "work_eperp"):
                assert token in txt, f"missing patch token {token} in solve_fixed.cpp"
    assert tot_gz == manifest["total_gz_bytes"], "total_gz_bytes mismatch"
    assert tot_raw == manifest["total_raw_bytes"], "total_raw_bytes mismatch"
    return solve_md5, solve_fixed_sha


def check_shards_and_summary(shards: List[dict], summary: dict) -> dict:
    assert len(shards) == 4, "expected 4 shards"
    cases: List[dict] = []
    for idx, sh in enumerate(shards):
        assert sh.get("problem") == "PC-755", f"bad problem in shard {idx}"
        assert sh.get("task") == idx, f"bad task in shard {idx}"
        assert sh.get("failed") == 0, f"nonzero failed in shard {idx}"
        assert len(sh.get("cases", [])) == 128, f"expected 128 cases in shard {idx}"
        cases.extend(sh["cases"])

    assert len(cases) == 512, f"expected 512 total cases, got {len(cases)}"
    seen = set()
    by_key: Dict[Tuple[int, int], List[dict]] = {}
    n_snaps = 0
    max_gauss = 0.0
    max_divB = 0.0
    max_etot_resid = 0.0
    max_rand_resid = 0.0
    max_spec_err = 0.0
    max_dP = 0.0
    max_eb0_err = 0.0
    max_ee0_err = 0.0

    for c in cases:
        assert c.get("complete") is True, f"incomplete run case={c.get('case')}"
        key = (c["case"], c["seed_pair"], c["ppc"])
        assert key not in seen, f"duplicate run key {key}"
        seen.add(key)
        assert c["grid"] == [NX, NY, 1], "unexpected grid"
        assert math.isclose(c["dx"], DX, abs_tol=1e-12), "unexpected dx"
        assert math.isclose(c["dt"], DT, abs_tol=1e-12), "unexpected dt"
        assert c["mi_me"] == MI_ME, "unexpected mi_me"
        assert math.isclose(c["B0"], B0, abs_tol=1e-12), "unexpected B0"
        ser = c["series"]
        assert len(ser) == 33, f"expected 33 snapshots, got {len(ser)}"
        assert ser[0]["t"] == 0.0, "expected t0 == 0"
        assert math.isclose(ser[-1]["t"], 133.32, abs_tol=1e-6), "unexpected t_end"
        s0 = ser[0]
        eb0_err = abs(s0["Eb"] - EB0_ANALYTIC)
        ee0_err = abs(s0["Ee"] - EE0_ANALYTIC)
        assert eb0_err <= 1e-8, f"Eb(0) mismatch: {eb0_err}"
        assert ee0_err <= 1e-10, f"Ee(0) Helmholtz mismatch: {ee0_err}"
        max_eb0_err = max(max_eb0_err, eb0_err)
        max_ee0_err = max(max_ee0_err, ee0_err)
        for s in ser:
            n_snaps += 1
            vals = [
                s["t"], s["Eb"], s["Ee"], s["gauss"], s["divB"], s["Etot"],
                s["Elsasser_plus"], s["Elsasser_minus"],
                *s["P"],
            ]
            for sp in s["species"]:
                vals.extend([
                    sp["kinetic"], sp["bulk"], sp["random"],
                    sp["tail_frame"], sp["jet_max"], sp["JdotE"],
                ])
                vals.extend(sp["spectrum"])
            for v in vals:
                assert math.isfinite(v), f"non-finite value detected: {v}"
            assert s["gauss"] <= 1e-17, f"gauss violation: {s['gauss']}"
            assert s["divB"] <= 1e-17, f"divB violation: {s['divB']}"
            max_gauss = max(max_gauss, s["gauss"])
            max_divB = max(max_divB, s["divB"])
            et_calc = s["Eb"] + s["Ee"] + s["species"][0]["kinetic"] + s["species"][1]["kinetic"]
            et_res = abs(s["Etot"] - et_calc)
            assert et_res <= 1e-10, f"Etot residual violation: {et_res}"
            max_etot_resid = max(max_etot_resid, et_res)
            for sp in s["species"]:
                r_res = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                assert r_res <= 1e-10, f"random residual violation: {r_res}"
                max_rand_resid = max(max_rand_resid, r_res)
                assert len(sp["spectrum"]) == 80, "bad spectrum length"
                s_err = abs(sum(sp["spectrum"]) - 1.0)
                assert s_err <= 1e-7, f"spectrum sum violation: {s_err}"
                max_spec_err = max(max_spec_err, s_err)
            dP = math.sqrt(sum((s["P"][k] - s0["P"][k]) ** 2 for k in range(3)))
            assert dP <= 2e-5, f"momentum drift violation: {dP}"
            max_dP = max(max_dP, dP)
        by_key.setdefault((c["case"], c["ppc"]), []).append(c)

    assert n_snaps == 16896, f"expected 16896 snapshots, got {n_snaps}"
    inv = summary["invariants"]
    assert math.isclose(inv["max_gauss"], max_gauss, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(inv["max_divB"], max_divB, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(inv["max_etot_resid"], max_etot_resid, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(inv["max_rand_resid"], max_rand_resid, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(inv["max_spec_err"], max_spec_err, rel_tol=1e-9, abs_tol=1e-12)
    assert math.isclose(inv["max_dP"], max_dP, rel_tol=1e-9, abs_tol=1e-10)
    assert math.isclose(inv["helmholtz_retention_fraction"], HELMHOLTZ_RET, abs_tol=1e-12)

    # Recompute and cross-check all 16 strata + 8 extrapolations
    strata_rows = {}
    for cid in range(8):
        for ppc in (16, 32):
            runs = by_key[(cid, ppc)]
            assert len(runs) == 32, f"expected 32 runs for c={cid}, ppc={ppc}"
            m_deb, _ = ms([r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in runs])
            m_dee, _ = ms([r["series"][-1]["Ee"] - r["series"][0]["Ee"] for r in runs])
            m_det, _ = ms([r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in runs])
            m_dki, se_dki = ms([r["series"][-1]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in runs])
            m_dke, se_dke = ms([r["series"][-1]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in runs])
            m_dri, se_dri = ms([r["series"][-1]["species"][0]["random"] - r["series"][0]["species"][0]["random"] for r in runs])
            m_dre, se_dre = ms([r["series"][-1]["species"][1]["random"] - r["series"][0]["species"][1]["random"] for r in runs])
            m_jee, _ = ms([
                sum(
                    0.5 * (r["series"][k + 1]["species"][1]["JdotE"] + r["series"][k]["species"][1]["JdotE"])
                    * (r["series"][k + 1]["t"] - r["series"][k]["t"])
                    for k in range(32)
                )
                for r in runs
            ])
            ts_late = [runs[0]["series"][k]["t"] for k in range(8, 33)]
            ki_late = [sum(r["series"][k]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in runs) / len(runs) for k in range(8, 33)]
            ke_late = [sum(r["series"][k]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in runs) / len(runs) for k in range(8, 33)]
            et_late = [sum(r["series"][k]["Etot"] - r["series"][0]["Etot"] for r in runs) / len(runs) for k in range(8, 33)]
            sr = summary["strata"][2 * cid + (0 if ppc == 16 else 1)]
            assert sr["case"] == cid and sr["ppc"] == ppc
            assert math.isclose(sr["dEb_mean"], m_deb, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEe_mean"], m_dee, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEtot_mean"], m_det, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_mean"], m_dki, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_e_mean"], m_dke, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["Qi_Qe_kinetic"], m_dki / m_dke, rel_tol=1e-9, abs_tol=1e-12), (
                f"summary Qi_Qe_kinetic mismatch c={cid} ppc={ppc}"
            )
            assert math.isclose(sr["Qi_Qe_random"], m_dri / m_dre, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["int_JdotE_e"], m_jee, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["slope_t33_133_dEk_i"], ols_slope(ts_late, ki_late), rel_tol=1e-9, abs_tol=1e-14)
            assert math.isclose(sr["slope_t33_133_dEk_e"], ols_slope(ts_late, ke_late), rel_tol=1e-9, abs_tol=1e-14)
            assert math.isclose(sr["slope_t33_133_dEtot"], ols_slope(ts_late, et_late), rel_tol=1e-9, abs_tol=1e-14)
            strata_rows[(cid, ppc)] = (m_dki, se_dki, m_dke, se_dke, m_det, m_deb, m_jee)

    for cid in range(8):
        ex = summary["extrapolations"][cid]
        i16, si16, e16, se16, t16, _, _ = strata_rows[(cid, 16)]
        i32, si32, e32, se32, t32, _, _ = strata_rows[(cid, 32)]
        ki0 = 2.0 * i32 - i16
        ke0 = 2.0 * e32 - e16
        assert math.isclose(ex["Qi_Qe_kinetic_extrap_0"], ki0 / ke0, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(ex["dEtot_ratio_16_32"], t16 / t32, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(ex["K19_Qi_Qe"], k19(ex["beta_i"], ex["Ti_Te"]), rel_tol=1e-9, abs_tol=1e-12)
        di = i32 - i16
        sdi = math.hypot(si32, si16)
        assert math.isclose(ex["shift_32_minus_16_dEk_i_z"], di / sdi, rel_tol=1e-9, abs_tol=1e-9)

    # Verify analytic curl(B) step-1 displacement prediction, MODE 0/2/4/5/6 consistency, and zero-wave thermal64 monotonicity
    et_ctrl = summary["local_controls"]["early_transient_c7_ppc32_rep1"]
    step1_pred = -0.5 * sum(((l * KY) ** 2 + KX ** 2) * AMP ** 2 for l in (1, 2, 3)) * DT ** 2
    assert math.isclose(et_ctrl["analytic_step1_dEb_J0"], step1_pred, rel_tol=1e-9)
    assert abs(et_ctrl["mode0_orig"]["t0p04"]["dEb"] - step1_pred) / abs(step1_pred) < 0.01
    m0_et = et_ctrl["mode0_orig"]
    m6_et = et_ctrl["mode6_curlB_divE_HallEz"]
    for mkey in ("mode0_orig", "mode2_divE_only", "mode4_curlB_plus_divE", "mode5_curlB_only", "mode6_curlB_divE_HallEz"):
        mm = et_ctrl[mkey]
        t16 = mm["t16p00"]
        assert math.isclose(t16["dEki"], t16["dBulki"] + t16["dRandi"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(t16["dEke"], t16["dBulke"] + t16["dRande"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(mm["t16_ratios_own_t0"]["dEki_over_dEke"], t16["dEki"] / t16["dEke"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(mm["t16_ratios_own_t0"]["dRandi_over_dRande"], t16["dRandi"] / t16["dRande"], rel_tol=1e-9, abs_tol=1e-12)
        cm = mm["t16_from_mode0_t0"]
        assert math.isclose(cm["dEki"], mm["t0_abs"]["Eki"] + t16["dEki"] - m0_et["t0_abs"]["Eki"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(cm["dEke"], mm["t0_abs"]["Eke"] + t16["dEke"] - m0_et["t0_abs"]["Eke"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(cm["dBulki"], mm["t0_abs"]["Bulki"] + t16["dBulki"] - m0_et["t0_abs"]["Bulki"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(cm["dBulke"], mm["t0_abs"]["Bulke"] + t16["dBulke"] - m0_et["t0_abs"]["Bulke"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(cm["dRandi"], mm["t0_abs"]["Randi"] + t16["dRandi"] - m0_et["t0_abs"]["Randi"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(cm["dRande"], mm["t0_abs"]["Rande"] + t16["dRande"] - m0_et["t0_abs"]["Rande"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(cm["dEki_over_dEke"], cm["dEki"] / cm["dEke"], rel_tol=1e-9, abs_tol=1e-12), (
            f"common-ref dEki_over_dEke mismatch for {mkey}"
        )
        assert math.isclose(cm["dRandi_over_dRande"], cm["dRandi"] / cm["dRande"], rel_tol=1e-9, abs_tol=1e-12)
    off = et_ctrl["t0_offset_mode6_minus_mode0"]
    for k in ("Eb", "Ee", "Etot", "Eki", "Eke", "Bulki", "Bulke", "Randi", "Rande"):
        assert math.isclose(off[k], m6_et["t0_abs"][k] - m0_et["t0_abs"][k], rel_tol=1e-9, abs_tol=1e-12)
    red = et_ctrl["mode6_vs_mode0_reduction_factors"]
    assert math.isclose(red["dEb_t0p04"], m0_et["t0p04"]["dEb"] / m6_et["t0p04"]["dEb"], rel_tol=1e-9)
    assert math.isclose(red["dEb_t0p40"], m0_et["t0p40"]["dEb"] / m6_et["t0p40"]["dEb"], rel_tol=1e-9)
    assert math.isclose(red["dEke_t0p40"], m0_et["t0p40"]["dEke"] / m6_et["t0p40"]["dEke"], rel_tol=1e-9)
    assert math.isclose(red["dEke_t2p00"], m0_et["t2p00"]["dEke"] / m6_et["t2p00"]["dEke"], rel_tol=1e-9)

    th = summary["local_controls"]["thermal_baseline_64x32_t133p32"]
    assert len(th) == 16
    c7_th = {row["ppc"]: row for row in th if row["c"] == 7}
    assert set(c7_th.keys()) == {16, 32, 64, 128}
    assert c7_th[16]["dEki"] < c7_th[32]["dEki"] < c7_th[64]["dEki"] < c7_th[128]["dEki"] < 0.0

    return {
        "total_runs": len(cases),
        "total_snapshots": n_snaps,
        "max_gauss": max_gauss,
        "max_divB": max_divB,
        "max_etot_resid": max_etot_resid,
        "max_rand_resid": max_rand_resid,
        "max_spec_err": max_spec_err,
        "max_dP": max_dP,
        "max_eb0_err": max_eb0_err,
        "max_ee0_err": max_ee0_err,
        "step1_pred_J0": step1_pred,
        "strata_rows": strata_rows,
    }


def run_tamper_tests(shards: List[dict], summary: dict, data_manifest: dict) -> int:
    # Build minimal shallow-copied mutants (copy only shard 0 case 0 to stay fast and exact).
    def mutate_shards(fn):
        s_copy = list(shards)
        sh0 = dict(shards[0])
        c_list = list(sh0["cases"])
        c0 = copy.deepcopy(c_list[0])
        c_list[0] = c0
        fn(c0, c_list)
        sh0["cases"] = c_list
        s_copy[0] = sh0
        return s_copy

    tests = [
        ("T1_Eb0_analytic", lambda c0, _: c0["series"][0].__setitem__("Eb", c0["series"][0]["Eb"] + 1e-5), None, None),
        ("T2_Ee0_Helmholtz", lambda c0, _: c0["series"][0].__setitem__("Ee", c0["series"][0]["Ee"] + 1e-6), None, None),
        ("T3_Etot_balance", lambda c0, _: c0["series"][-1].__setitem__("Etot", c0["series"][-1]["Etot"] + 1e-6), None, None),
        ("T4_random_identity", lambda c0, _: c0["series"][-1]["species"][0].__setitem__("random", c0["series"][-1]["species"][0]["random"] + 1e-6), None, None),
        ("T5_gauss_bound", lambda c0, _: c0["series"][-1].__setitem__("gauss", 1e-10), None, None),
        ("T6_divB_bound", lambda c0, _: c0["series"][-1].__setitem__("divB", 1e-10), None, None),
        ("T7_spectrum_norm", lambda c0, _: c0["series"][-1]["species"][0]["spectrum"].__setitem__(0, c0["series"][-1]["species"][0]["spectrum"][0] + 1e-3), None, None),
        ("T8_momentum_drift", lambda c0, _: c0["series"][-1]["P"].__setitem__(0, c0["series"][-1]["P"][0] + 1e-3), None, None),
        ("T9_nan_injection", lambda c0, _: c0["series"][-1].__setitem__("Eb", float("nan")), None, None),
        ("T10_incomplete_flag", lambda c0, _: c0.__setitem__("complete", False), None, None),
        ("T11_duplicate_key", lambda c0, cl: cl.__setitem__(1, copy.deepcopy(c0)), None, None),
    ]

    passed = 0
    for name, fn, _, _ in tests:
        mutated = mutate_shards(fn)
        try:
            check_shards_and_summary(mutated, summary)
        except AssertionError:
            passed += 1
            print(f"TAMPER {name}: REJECTED")
        else:
            raise SystemExit(f"FAIL: tamper test {name} was NOT rejected!")

    # T12: summary.json Qi_Qe_kinetic perturbation
    sum_mut = copy.deepcopy(summary)
    sum_mut["strata"][15]["Qi_Qe_kinetic"] += 0.01
    try:
        check_shards_and_summary(shards, sum_mut)
    except AssertionError:
        passed += 1
        print("TAMPER T12_summary_QiQe: REJECTED")
    else:
        raise SystemExit("FAIL: tamper test T12_summary_QiQe was NOT rejected!")

    # T13: data/manifest.json raw_sha256 mismatch
    man_mut = copy.deepcopy(data_manifest)
    old = man_mut["files"]["solve.cpp.gz"]["raw_sha256"]
    man_mut["files"]["solve.cpp.gz"]["raw_sha256"] = ("0" if old[0] != "0" else "1") + old[1:]
    try:
        verify_data_manifest(man_mut, DATA)
    except AssertionError:
        passed += 1
        print("TAMPER T13_manifest_sha256: REJECTED")
    else:
        raise SystemExit("FAIL: tamper test T13_manifest_sha256 was NOT rejected!")

    # T14: MODE 6 common-reference t=16 heating ratio perturbation
    sum_mut2 = copy.deepcopy(summary)
    sum_mut2["local_controls"]["early_transient_c7_ppc32_rep1"]["mode6_curlB_divE_HallEz"]["t16_from_mode0_t0"]["dEki_over_dEke"] += 0.1
    try:
        check_shards_and_summary(shards, sum_mut2)
    except AssertionError:
        passed += 1
        print("TAMPER T14_mode6_common_ref: REJECTED")
    else:
        raise SystemExit("FAIL: tamper test T14_mode6_common_ref was NOT rejected!")

    return passed


def main() -> int:
    data_manifest = json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))
    solve_md5, solve_fixed_sha = verify_data_manifest(data_manifest, DATA)
    print(f"DATA_MANIFEST: OK (7 gz files, {data_manifest['total_gz_bytes']} gz / {data_manifest['total_raw_bytes']} raw bytes)")
    print(f"SOLVE_CPP_MD5: {solve_md5} (shared with PC-8963 #7317, PC-4227, PC-4850)")
    print(f"SOLVE_FIXED_SHA256: {solve_fixed_sha}")

    shards = [
        json.loads(gzip.decompress((DATA / f"results_{i}.json.gz").read_bytes()))
        for i in range(4)
    ]
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    stats = check_shards_and_summary(shards, summary)

    print(f"ARCHIVE: {stats['total_runs']}/512 complete, failed=0, {stats['total_snapshots']} snapshots")
    print(
        f"INVARIANTS: max_gauss={stats['max_gauss']:.4e} max_divB={stats['max_divB']:.4e} "
        f"max_etot_resid={stats['max_etot_resid']:.4e} max_rand_resid={stats['max_rand_resid']:.4e} "
        f"max_spec_err={stats['max_spec_err']:.4e} max_dP={stats['max_dP']:.4e}"
    )
    print(
        f"INIT_ANALYTIC: Eb0={EB0_ANALYTIC:.9f} (max_err={stats['max_eb0_err']:.3e}) "
        f"Ee0_proj={EE0_ANALYTIC:.9e} (ret={HELMHOLTZ_RET:.6f}, max_err={stats['max_ee0_err']:.3e}) "
        f"step1_dEb_J0={stats['step1_pred_J0']:.4e}"
    )
    print("STRATA_PPC_SUMMARY:")
    for e in summary["extrapolations"]:
        cid = e["case"]
        s16 = summary["strata"][2 * cid]
        s32 = summary["strata"][2 * cid + 1]
        print(
            f"  c={cid} beta={e['beta']:.2f} Ti/Te={e['Ti_Te']} beta_i={e['beta_i']:.4f} "
            f"dx/lDe={e['dx_over_lambda_De']:.2f} vthe/vA={e['v_the_over_vA']:.3f} | "
            f"dEt/|dEb|=({100*s16['dEtot_over_abs_dEb']:.2f}%,{100*s32['dEtot_over_abs_dEb']:.2f}%) | "
            f"Qi/Qe=({s16['Qi_Qe_kinetic']:.4f},{s32['Qi_Qe_kinetic']:.4f}->extrap {e['Qi_Qe_kinetic_extrap_0']:.4f}+/-{e['Qi_Qe_kinetic_extrap_0_se']:.4f}) | "
            f"shift_i={e['shift_32_minus_16_dEk_i']:+.3e}({e['shift_32_minus_16_dEk_i_z']:+.1f}sig) | "
            f"K19={e['K19_Qi_Qe']:.4f}"
        )
    et = summary["local_controls"]["early_transient_c7_ppc32_rep1"]
    m0 = et["mode0_orig"]
    m6 = et["mode6_curlB_divE_HallEz"]
    red = et["mode6_vs_mode0_reduction_factors"]
    print(
        f"EARLY_TRANSIENT_C7_PPC32_REP1: "
        f"dEb0.04=({m0['t0p04']['dEb']:.3e}->{m6['t0p04']['dEb']:.3e},{red['dEb_t0p04']:.1f}x) "
        f"dEb0.40=({m0['t0p40']['dEb']:.3e}->{m6['t0p40']['dEb']:.3e},{red['dEb_t0p40']:.1f}x) "
        f"dEke2.00=({m0['t2p00']['dEke']:+.3e}->{m6['t2p00']['dEke']:+.3e},{red['dEke_t2p00']:.1f}x) "
        f"dEki4.00=({m0['t4p00']['dEki']:+.3e}->{m6['t4p00']['dEki']:+.3e}) "
        f"dEke0_off={et['t0_offset_mode6_minus_mode0']['Eke']:+.3e} "
        f"t16_own_ratio=({m0['t16_ratios_own_t0']['dEki_over_dEke']:.3f}->{m6['t16_ratios_own_t0']['dEki_over_dEke']:.3f}) "
        f"t16_common_m0t0_ratio={m6['t16_from_mode0_t0']['dEki_over_dEke']:.3f} "
        f"t16_rand_ratio=({m0['t16_ratios_own_t0']['dRandi_over_dRande']:.3f},{m6['t16_ratios_own_t0']['dRandi_over_dRande']:.3f})"
    )
    print("TAMPER_TESTS:")
    n_tamper = run_tamper_tests(shards, summary, data_manifest)
    print(f"VERDICT: PASS ({n_tamper}/{n_tamper} tamper tests rejected)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
