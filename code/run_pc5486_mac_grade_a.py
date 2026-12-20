"""
Apple Silicon 12-Core Grade-A Production Runner for PC-005486
"""
import concurrent.futures, json, os, pathlib, subprocess, time

BASE = pathlib.Path("/Users/jw/fermion-sign/scratch/openrsi-2026-12-19")
ENV = os.environ.copy()
ENV["VECLIB_MAXIMUM_THREADS"] = "1"

exe = str(BASE / "PC-005486/code/cpafqmc_grade_a_mac")
out_dir = BASE / "PC-005486/data/mac_grade_a"
out_dir.mkdir(parents=True, exist_ok=True)

specs = [
    # (tag, Lx, Ly, Nup, Ndn, bc, trial, ueff, d0, nw, eq, blk, stp, bp, rel)
    ("ga_8x4_cyl_pbcs10",    8,  4, 14, 14, "cyl", "pbcs",   2.5, 0.10, 256, 120,  8, 35, 40, 12),
    ("ga_8x4_pbc_pbcs10",    8,  4, 14, 14, "pbc", "pbcs",   2.5, 0.10, 256, 120,  8, 35, 40, 12),
    ("ga_8x8_cyl_pbcs10",    8,  8, 28, 28, "cyl", "pbcs",   2.5, 0.10, 200, 100,  8, 30, 35, 10),
    ("ga_8x8_pbc_pbcs10",    8,  8, 28, 28, "pbc", "pbcs",   2.5, 0.10, 200, 100,  8, 30, 35, 10),
    ("ga_8x8_cyl_uhf2p5",    8,  8, 28, 28, "cyl", "uhf_p4", 2.5, 0.10, 256, 120,  8, 35, 40, 12),
    ("ga_8x8_pbc_uhf2p5",    8,  8, 28, 28, "pbc", "uhf_p4", 2.5, 0.10, 256, 120,  8, 35, 40, 12),
    ("ga_10x10_cyl_uhf2p5", 10, 10, 44, 44, "cyl", "uhf_p4", 2.5, 0.10, 192, 100,  8, 30, 35,  0),
    ("ga_10x10_pbc_uhf2p5", 10, 10, 44, 44, "pbc", "uhf_p4", 2.5, 0.10, 192, 100,  8, 30, 35,  0),
    ("ga_12x6_cyl_uhf2p5",  12,  6, 32, 31, "cyl", "uhf_p4", 2.5, 0.10, 256, 120,  8, 35, 40,  0),
    ("ga_12x6_pbc_uhf2p5",  12,  6, 32, 31, "pbc", "uhf_p4", 2.5, 0.10, 256, 120,  8, 35, 40,  0),
    ("ga_12x12_pbc_uhf2p5", 12, 12, 63, 63, "pbc", "uhf_p4", 2.5, 0.10, 256, 100, 10, 30, 35,  0),
    ("ga_12x12_cyl_uhf2p5", 12, 12, 63, 63, "cyl", "uhf_p4", 2.5, 0.10, 192,  80,  8, 25, 30,  0),
    ("ga_16x8_pbc_pbcs10",  16,  8, 56, 56, "pbc", "pbcs",   2.5, 0.10, 128,  80,  6, 25, 30,  0),
    ("ga_16x8_cyl_pbcs10",  16,  8, 56, 56, "cyl", "pbcs",   2.5, 0.10, 128,  80,  6, 25, 30,  0),
]

def run_one(sp):
    tag, Lx, Ly, Nu, Nd, bc, trial, ueff, d0, nw, eq, blk, stp, bp, rel = sp
    out_json = out_dir / f"{tag}.json"
    t0 = time.time()
    cmd = [
        exe, "--Lx", str(Lx), "--Ly", str(Ly), "--Nup", str(Nu), "--Ndn", str(Nd),
        "--U", "8.0", "--tp", "-0.25", "--bc", bc, "--trial", trial,
        "--ueff", f"{ueff:.2f}", "--delta0", f"{d0:.2f}",
        "--walkers", str(nw), "--eq", str(eq), "--blocks", str(blk),
        "--steps", str(stp), "--bp", str(bp), "--rel", str(rel),
        "--seed", "2026", "--tag", tag, "--out", str(out_json)
    ]
    subprocess.run(cmd, check=True, env=ENV, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    d = json.loads(out_json.read_text())
    d["wall_s"] = round(time.time() - t0, 1)
    print(f"[DONE {d['wall_s']:5.1f}s] {tag:22s} | Emix={d['E_mix']:+.5f}±{d['E_mix_err']:.5f} | Ebp={d['E_bp']:+.5f}±{d['E_bp_err']:.5f} | Mstr2={d['Mstr2']:.4f}", flush=True)
    return d

t_start = time.time()
print(f"Launching {len(specs)} PC-005486 Grade-A jobs across 12 Apple Silicon cores...", flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
    results = list(ex.map(run_one, specs))

(out_dir / "mac_grade_a_summary.json").write_text(json.dumps(results, indent=2))
print(f"ALL {len(results)} PC-005486 Grade-A jobs complete in {time.time()-t_start:.1f}s -> {out_dir / 'mac_grade_a_summary.json'}", flush=True)
