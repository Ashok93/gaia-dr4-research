"""Command line: ``gaia-bh {fetch,verify,freefall,coupling,crosschecks,paper,all}``."""

import argparse

import numpy as np


def cmd_fetch(args):
    from .data import fetch
    fetch(force=args.force)
    print("data/ is up to date" if not args.force else "re-downloaded data/ from the Gaia archive")


def cmd_verify(args):
    from .data import verify
    ok = verify()
    print("snapshots match data/SHA256SUMS" if ok else "CHECKSUM MISMATCH (data re-downloaded or modified)")


def cmd_freefall(args):
    from . import freefall
    S, res = freefall.run()
    print(f"{'BH':<11}{'P [d]':>7}{'a [au]':>8}{'e':>6}{'kappa':>14}{'cos psi':>16}")
    for s in sorted(S, key=lambda s: -s["kappa"][0].max())[:12]:
        print(f"{s['name']:<11}{s['P']:>7.0f}{s['a_au']:>8.2f}{s['e'][0]:>6.2f}"
              f"{np.array2string(s['kappa'][0], precision=2):>14}{np.array2string(s['cos_psi'][0], precision=2):>16}")
    for kind in ("uniform", "empirical", "thermal"):
        _, best, up, ts = res[kind]
        print(f"natal pdf {kind:<9}: |Delta| < {up:.3f} (95%), best fit {best:.3f}, TS {ts:.2f}")
    print(f"scrambled-orientation null p = {res['null_p']:.2f}; catalogue values only: < {res['point_estimates'][1]:.3f}; "
          f"all reflections marginalised: < {res['marg_uniform'][1]:.3f}")
    for name, up in res["variants"].items():
        print(f"robustness, {name}: |Delta| < {up:.3f}")
    for d, (b, up, cov) in res["inj"].items():
        print(f"injection Delta = {d:.2f}: median best fit {b:.3f}, median UL {up:.3f}, UL coverage {cov:.2f}")


def cmd_coupling(args):
    from . import coupling
    for name, (got, ref) in coupling.gate().items():
        print(f"GATE {name}: P(M_form < 2.2 | k=3) = {got:.2f}% (Andrae & El-Badry 2023: {ref}%)")
    for name, S in coupling.variants().items():
        r = {m: coupling.k_limits(S, m) for m in (1.4, 2.2, 3.0)}
        print(f"{name:<75} N={len(S):>2}  k=3 excluded at {r[1.4][1]:.1f} / {r[2.2][1]:.1f} / {r[3.0][1]:.1f} sigma"
              f" (M_min 1.4/2.2/3.0)  k95 = {r[2.2][2]:.2f}")


def cmd_crosschecks(args):
    from . import coupling, crosschecks
    K, kinP = crosschecks.kinematic_test()
    print(f"kinematic ages ({len(K)} systems): " + ", ".join(f"M_min {m}: {coupling.sigma(p):.1f} sigma" for m, p in kinP.items()))
    res, (ny, no) = crosschecks.birth_mass_test(coupling.systems("best"))
    for k, (my, mo, p) in res.items():
        print(f"birth masses young/old (N={ny}/{no}) for k={k:.0f}: {my:.1f} / {mo:.1f} Msun, p(old lighter) = {p:.2e}")


def cmd_paper(args):
    from .paper import build
    build()


def main():
    ap = argparse.ArgumentParser(prog="gaia-bh", description="Gaia DR4 black holes: free-fall and coupling tests")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("fetch", help="download the DR4 inputs (default: reuse data/ snapshots)")
    p.add_argument("--force", action="store_true", help="re-download from the Gaia archive")
    for name, fn in (("fetch", cmd_fetch), ("verify", cmd_verify), ("freefall", cmd_freefall), ("coupling", cmd_coupling),
                     ("crosschecks", cmd_crosschecks), ("paper", cmd_paper)):
        (p if name == "fetch" else sub.add_parser(name)).set_defaults(fn=fn)
    sub.add_parser("all", help="verify data, run every test and rebuild the paper").set_defaults(fn=None)
    args = ap.parse_args()
    if args.cmd == "all":
        for fn in (cmd_verify, cmd_freefall, cmd_coupling, cmd_crosschecks, cmd_paper):
            print(f"\n=== {fn.__name__[4:]} ===")
            fn(args)
    else:
        args.fn(args)


if __name__ == "__main__":
    main()
