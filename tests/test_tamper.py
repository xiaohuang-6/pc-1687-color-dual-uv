#!/usr/bin/env python3
"""
36+ tamper tests for PC-1687 verification suite.
Copies repo artifacts into a temporary directory, injects targeted single-bit /
single-entry corruptions, and asserts that the corresponding verifier (Python
theorem script, C++17 binary, or manifest check) REJECTS every single tamper.
Never modifies any file in the repository.
"""
from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from guard import enforce_no_optimize, sha256_file

enforce_no_optimize()

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
CPP_BIN = ROOT / "cpp" / "verify_pc1687"
SCRIPTS = ROOT / "scripts"


def run_cmd(cmd: list[str], cwd: Path, env: dict | None = None) -> subprocess.CompletedProcess:
    e = os.environ.copy()
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    if env:
        e.update(env)
    return subprocess.run(cmd, cwd=str(cwd), env=e, capture_output=True, text=True)


def check_manifest_in(repo_copy: Path) -> bool:
    mpath = repo_copy / "manifest.json"
    if not mpath.exists():
        return False
    m = json.loads(mpath.read_text(encoding="utf-8"))
    for entry in m["files"]:
        fp = repo_copy / entry["path"]
        if not fp.exists() or sha256_file(fp) != entry["sha256"]:
            return False
    return True


def make_sandbox(td: str) -> Path:
    sb = Path(td) / "repo"
    sb.mkdir()
    for sub in ("scripts", "data", "cpp"):
        shutil.copytree(ROOT / sub, sb / sub, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    if (ROOT / "manifest.json").exists():
        shutil.copy2(ROOT / "manifest.json", sb / "manifest.json")
    return sb


def main() -> None:
    results: list[tuple[str, bool, str]] = []

    def record(name: str, rejected: bool, detail: str = "") -> None:
        results.append((name, rejected, detail))
        if not rejected:
            print(f"  [TAMPER MISSED!] {name}: {detail}", file=sys.stderr)

    # 1. Optimization mode refusal tests (literal exit code 2!)
    for script_name in (
        "prove_t1_power_counting.py",
        "prove_t2_lower_loops.py",
        "prove_t3_t4_five_loop_audit.py",
        "prove_t5_five_loop_unsat.py",
        "prove_t6_literature_audit.py",
    ):
        r1 = run_cmd([sys.executable, "-O", "-B", str(SCRIPTS / script_name)], ROOT)
        record(f"opt_dash_O_{script_name}", r1.returncode == 2, f"rc={r1.returncode}")
        r2 = run_cmd([sys.executable, "-B", str(SCRIPTS / script_name)], ROOT, {"PYTHONOPTIMIZE": "1"})
        record(f"opt_PYOPT1_{script_name}", r2.returncode == 2, f"rc={r2.returncode}")

    r_sh = run_cmd(["bash", str(ROOT / "reproduce.sh")], ROOT, {"PYTHONOPTIMIZE": "1"})
    record("opt_PYOPT1_reproduce_sh", r_sh.returncode == 2, f"rc={r_sh.returncode}")

    # 2. T2 C++17 tamper tests (on isolated temp copies of t2_l3_verify.json)
    t2_orig = json.loads((DATA / "t2_l3_verify.json").read_text(encoding="utf-8"))
    t5_orig = json.loads((DATA / "t5_minimal_core.json").read_text(encoding="utf-8"))

    def cpp_rejects(t2_obj, t5_obj, name: str) -> None:
        with tempfile.TemporaryDirectory() as td:
            p2 = Path(td) / "t2.json"
            p5 = Path(td) / "t5.json"
            p2.write_text(json.dumps(t2_obj), encoding="utf-8")
            p5.write_text(json.dumps(t5_obj), encoding="utf-8")
            r = run_cmd([str(CPP_BIN), str(p2), str(p5)], ROOT)
            record(name, r.returncode != 0, f"rc={r.returncode}")

    # Sanity: untouched inputs PASS C++17!
    r_ok = run_cmd([str(CPP_BIN), str(DATA / "t2_l3_verify.json"), str(DATA / "t5_minimal_core.json")], ROOT)
    assert r_ok.returncode == 0, f"Baseline C++17 failed: {r_ok.stderr}"

    # T2 tampers (8 cases)
    m = copy.deepcopy(t2_orig); m["l3_k0_farkas"]["support"][0]["y"] += 1
    cpp_rejects(m, t5_orig, "t2_cpp_bump_farkas_y")

    m = copy.deepcopy(t2_orig); m["l3_k0_farkas"]["support"][0]["b"] += 1
    cpp_rejects(m, t5_orig, "t2_cpp_bump_farkas_b")

    m = copy.deepcopy(t2_orig); m["l3_k0_farkas"]["support"][0]["nz"][0][1] += 1
    cpp_rejects(m, t5_orig, "t2_cpp_bump_farkas_A_entry")

    m = copy.deepcopy(t2_orig); m["l3_k0_farkas"]["support"].pop()
    cpp_rejects(m, t5_orig, "t2_cpp_drop_farkas_row")

    m = copy.deepcopy(t2_orig); m["l3_k0_farkas"]["n_vars"] -= 1
    cpp_rejects(m, t5_orig, "t2_cpp_shrink_farkas_nvars")

    m = copy.deepcopy(t2_orig); m["l3_k0_farkas"]["support"] = []
    cpp_rejects(m, t5_orig, "t2_cpp_empty_farkas_support")

    m = copy.deepcopy(t2_orig); m["l3_k1_solution"]["sol_scaled"][0] += 1
    cpp_rejects(m, t5_orig, "t2_cpp_perturb_k1_sol_idx0")

    m = copy.deepcopy(t2_orig)
    nz_i = next(i for i, v in enumerate(m["l3_k1_solution"]["sol_scaled"]) if v != 0)
    m["l3_k1_solution"]["sol_scaled"][nz_i] += 1
    cpp_rejects(m, t5_orig, "t2_cpp_perturb_k1_sol_nonzero")

    m = copy.deepcopy(t2_orig); m["l3_k1_solution"]["sparse_check_eqs"][0]["rhs"] += 1
    cpp_rejects(m, t5_orig, "t2_cpp_perturb_k1_rhs")

    # 3. T5 C++17 & Python first-principles tamper tests (12 cases)
    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"][0]["y"] = str(int(m["farkas_certificate"]["support"][0]["y"]) + 1)
    cpp_rejects(t2_orig, m, "t5_cpp_bump_farkas_y")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"][0]["b"] = str(int(m["farkas_certificate"]["support"][0]["b"]) + 1)
    cpp_rejects(t2_orig, m, "t5_cpp_bump_farkas_b")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"][0]["nz"][0][1] = str(int(m["farkas_certificate"]["support"][0]["nz"][0][1]) + 1)
    cpp_rejects(t2_orig, m, "t5_cpp_bump_farkas_A_entry")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"].pop()
    cpp_rejects(t2_orig, m, "t5_cpp_drop_farkas_row")

    m = copy.deepcopy(t5_orig); m["core_graphs"][0]["vertices"].pop()
    cpp_rejects(t2_orig, m, "t5_cpp_drop_cubic_vertex")

    m = copy.deepcopy(t5_orig); m["core_graphs"][0]["vertices"][0][0] = 99
    cpp_rejects(t2_orig, m, "t5_cpp_bad_edge_label")

    m = copy.deepcopy(t5_orig); m["core_graphs"][0]["vertices"][0][0] = -m["core_graphs"][0]["vertices"][0][0]
    cpp_rejects(t2_orig, m, "t5_cpp_flip_edge_orientation")

    def py_t5_rejects(t5_obj, name: str) -> None:
        with tempfile.TemporaryDirectory() as td:
            sb = make_sandbox(td)
            (sb / "data" / "t5_minimal_core.json").write_text(json.dumps(t5_obj), encoding="utf-8")
            r = run_cmd([sys.executable, "-B", "scripts/prove_t5_five_loop_unsat.py"], sb)
            record(name, r.returncode != 0, f"rc={r.returncode}")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"][0]["y"] = str(int(m["farkas_certificate"]["support"][0]["y"]) + 1)
    py_t5_rejects(m, "t5_py_bump_farkas_y")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["y_dot_b"] = str(int(m["farkas_certificate"]["y_dot_b"]) + 1)
    py_t5_rejects(m, "t5_py_bad_y_dot_b")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"][0]["nz"][0][1] = str(int(m["farkas_certificate"]["support"][0]["nz"][0][1]) + 1)
    py_t5_rejects(m, "t5_py_forged_matrix_entry")

    m = copy.deepcopy(t5_orig); m["farkas_certificate"]["support"][0]["b"] = str(int(m["farkas_certificate"]["support"][0]["b"]) + 1)
    py_t5_rejects(m, "t5_py_forged_mc_rhs")

    # Tamper MC/AUT/J provenance if present
    sup = t5_orig["farkas_certificate"]["support"]
    mc_i = next((i for i, r in enumerate(sup) if r["provenance"]["kind"] == "MC"), None)
    if mc_i is not None:
        m = copy.deepcopy(t5_orig)
        m["farkas_certificate"]["support"][mc_i]["provenance"]["G_vec"][2] += 1
        py_t5_rejects(m, "t5_py_offshell_mc_gram")
    aut_i = next((i for i, r in enumerate(sup) if r["provenance"]["kind"] == "AUT"), None)
    if aut_i is not None:
        m = copy.deepcopy(t5_orig)
        m["farkas_certificate"]["support"][aut_i]["provenance"]["csgn"] *= -1
        py_t5_rejects(m, "t5_py_flipped_aut_csgn")
    j_i = next((i for i, r in enumerate(sup) if r["provenance"]["kind"] in ("J1", "J2", "J3")), None)
    if j_i is not None:
        m = copy.deepcopy(t5_orig)
        m["farkas_certificate"]["support"][j_i]["provenance"]["G_vec"][0] += 1
        py_t5_rejects(m, "t5_py_corrupted_jacobi_gram")
    ng_i = next((i for i, r in enumerate(sup) if r["provenance"]["kind"] == "NGON"), None)
    if ng_i is not None:
        m = copy.deepcopy(t5_orig)
        m["farkas_certificate"]["support"][ng_i]["provenance"]["rqq"] += 1
        py_t5_rejects(m, "t5_py_corrupted_ngon_rqq")

    # 4. T3 & T4 derived-audit tamper tests (6 cases)
    t3_orig = json.loads((DATA / "results_t3.json").read_text(encoding="utf-8"))
    t4_orig = json.loads((DATA / "results_t4.json").read_text(encoding="utf-8"))

    def py_t34_rejects(t3_obj, t4_obj, name: str) -> None:
        with tempfile.TemporaryDirectory() as td:
            sb = make_sandbox(td)
            (sb / "data" / "results_t3.json").write_text(json.dumps(t3_obj), encoding="utf-8")
            (sb / "data" / "results_t4.json").write_text(json.dumps(t4_obj), encoding="utf-8")
            r = run_cmd([sys.executable, "-B", "scripts/prove_t3_t4_five_loop_audit.py", "--verify-derived"], sb)
            record(name, r.returncode != 0, f"rc={r.returncode}")

    m3 = copy.deepcopy(t3_orig); m3["n_original_diagrams"] = 411
    py_t34_rejects(m3, t4_orig, "t3_bad_410_partition")

    m3 = copy.deepcopy(t3_orig); m3["max_ldeg_hist"]["5"] = 1
    py_t34_rejects(m3, t4_orig, "t3_ldeg_exceeds_4")

    m3 = copy.deepcopy(t3_orig); m3["aut_sym_failures"] = 1
    py_t34_rejects(m3, t4_orig, "t3_nonzero_aut_failure")

    m3 = copy.deepcopy(t3_orig); m3["ngon_box_violations"] = 1
    py_t34_rejects(m3, t4_orig, "t3_nonzero_ngon_box_viol")

    m4 = copy.deepcopy(t4_orig); m4["total_edge_flips"] = 12031
    py_t34_rejects(t3_orig, m4, "t4_bad_total_edge_flips")

    m4 = copy.deepcopy(t4_orig); m4["two_term_fails"] += 1
    py_t34_rejects(t3_orig, m4, "t4_inconsistent_two_term_sum")

    # 5. T6 cross-consistency & manifest tamper tests (4 cases)
    with tempfile.TemporaryDirectory() as td:
        sb = make_sandbox(td)
        t1_m = json.loads((sb / "data" / "results_t1.json").read_text(encoding="utf-8"))
        for row in t1_m["ladder_L1_to_L10"]:
            if row["L"] == 5:
                row["Dc_SYM_exact"] = "28/5"
        (sb / "data" / "results_t1.json").write_text(json.dumps(t1_m), encoding="utf-8")
        r = run_cmd([sys.executable, "-B", "scripts/prove_t6_literature_audit.py"], sb)
        record("t6_bad_t1_Dc_SYM", r.returncode != 0, f"rc={r.returncode}")

    with tempfile.TemporaryDirectory() as td:
        sb = make_sandbox(td)
        t2_m = json.loads((sb / "data" / "results_t2.json").read_text(encoding="utf-8"))
        t2_m["L3"]["n_no_triangle_cubic_graphs"] = 16
        (sb / "data" / "results_t2.json").write_text(json.dumps(t2_m), encoding="utf-8")
        r = run_cmd([sys.executable, "-B", "scripts/prove_t6_literature_audit.py"], sb)
        record("t6_bad_t2_17_graphs", r.returncode != 0, f"rc={r.returncode}")

    with tempfile.TemporaryDirectory() as td:
        sb = make_sandbox(td)
        t3_m = json.loads((sb / "data" / "results_t3.json").read_text(encoding="utf-8"))
        t3_m["n_diagrams"] = 751
        (sb / "data" / "results_t3.json").write_text(json.dumps(t3_m), encoding="utf-8")
        r = run_cmd([sys.executable, "-B", "scripts/prove_t6_literature_audit.py"], sb)
        record("t6_bad_t3_752_diagrams", r.returncode != 0, f"rc={r.returncode}")

    if (ROOT / "manifest.json").exists():
        with tempfile.TemporaryDirectory() as td:
            sb = make_sandbox(td)
            p = sb / "data" / "results_t1.json"
            p.write_text(p.read_text(encoding="utf-8") + " ", encoding="utf-8")
            record("manifest_detects_modified_t1", not check_manifest_in(sb))
        with tempfile.TemporaryDirectory() as td:
            sb = make_sandbox(td)
            (sb / "data" / "results_t6.json").unlink()
            record("manifest_detects_missing_t6", not check_manifest_in(sb))

    n_total = len(results)
    n_pass = sum(1 for _, ok, _ in results if ok)
    print(f"TAMPER SUITE: {n_pass}/{n_total} rejected")
    assert n_pass == n_total, f"Only {n_pass}/{n_total} tamper tests rejected!"


if __name__ == "__main__":
    main()
