"""Build the offline report. Use --check to recheck existing outputs."""

from pathlib import Path
import sys, argparse, runpy

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="test existing files without rebuilding"
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to keep checks enabled.")
    if not args.check:
        import figures, peaks, conformers, torsion_scan

        for label, fn in [
            ("Graph rules", figures.main),
            ("Peak comparison", peaks.main),
            ("Conformer generation", conformers.main),
            ("Relaxed scan", torsion_scan.run),
        ]:
            print("Building", label, flush=True)
            fn()
    for test in sorted((ROOT / "tests").glob("*.py")):
        runpy.run_path(str(test), run_name="__main__")
    if not args.check:
        from report import generate

        generate()
    print("All checks passed. Open", ROOT / "FragmentAI.html")


if __name__ == "__main__":
    main()
