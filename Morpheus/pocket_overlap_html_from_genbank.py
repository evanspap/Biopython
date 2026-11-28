"""Generate one protein's interactive HTML directly from explicit source inputs.

Reuses the existing complete-GenBank extractor, V3 ordering, and cyclic exporter.
Does not read historical result folders. Each invocation requires a new output root.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from datetime import datetime, timezone
from pocket_overlap_structure_3d import DEFAULT_NGL


def commands(args):
    here = Path(__file__).resolve().parent
    analysis = here.parent / "Intersection_graphs"
    raw = args.out_dir / "complete"
    ordered = args.out_dir / "ordered"
    html = args.out_dir / "html" / args.protein
    extract = [sys.executable, str(analysis / "genbank_pairwise_overlap_complete_v2.py"),
               "--genbank-root", str(args.genbank_root),
               "--protein", args.protein, "--out-dir", str(raw)]
    if args.selected_tsv:
        extract += ["--selected-tsv", str(args.selected_tsv)]
    order = [sys.executable, str(analysis / "three_method_overlap_order_v3.py"),
             "--batch-root", str(raw), "--counts-root", str(raw),
             "--protein", args.protein, "--percentage-policy", "exact",
             "--drop-globally-below", str(args.drop_globally_below),
             "--out-dir", str(ordered)]
    render = [sys.executable, str(here / "pocket_overlap_cyclic_panels_explicit_image.py"),
              "--protein", args.protein, "--ordering", "common", "--html-only",
              "--structure-image", str(args.structure_image),
              "--genbank-root", str(args.genbank_root),
              "--residue-root", str(raw / "QC"),
              "--ordered-root", str(ordered), "--out-dir", str(html)]
    if getattr(args, "structure_pdb", None):
        render += ["--structure-pdb", str(args.structure_pdb), "--ngl-js", str(args.ngl_js)]
    return [("extract", extract), ("order_v3", order), ("html", render)]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--protein", required=True)
    p.add_argument("--genbank-root", type=Path, required=True)
    p.add_argument("--structure-image", type=Path, required=True)
    p.add_argument("--structure-pdb", type=Path, help="Optional AlphaFold PDB for offline interactive HTML panel A")
    p.add_argument("--ngl-js", type=Path, default=DEFAULT_NGL)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--drop-globally-below", type=float, default=50,
                   help="Existing global threshold filter, default 50 percent")
    p.add_argument("--selected-tsv", type=Path,
                   help="Optional original selected-triple validation; does not constrain ordering")
    p.add_argument("--dry-run", action="store_true",
                   help="Print the exact stage argument lists without executing or writing files")
    args = p.parse_args(argv)
    if not args.protein.isalnum():
        p.error("Protein identifier must be alphanumeric")
    if not 0 <= args.drop_globally_below <= 100:
        p.error("Threshold must be between 0 and 100")
    for attr in ("genbank_root", "structure_image", "out_dir", "selected_tsv", "structure_pdb", "ngl_js"):
        value = getattr(args, attr)
        if value is not None:
            setattr(args, attr, value.expanduser().resolve())
    source = args.genbank_root / (args.protein + ".gb")
    inputs = [source, args.structure_image]
    if args.structure_pdb:
        inputs += [args.structure_pdb, args.ngl_js]
    if args.selected_tsv:
        inputs.append(args.selected_tsv)
    stages = commands(args)
    for file in inputs + [Path(cmd[1]) for _, cmd in stages]:
        if not file.is_file():
            p.error("Missing input or script: " + str(file))
    if args.out_dir.exists():
        p.error("Choose a new output directory: " + str(args.out_dir))
    for name, cmd in stages:
        print(name + ": " + json.dumps(cmd, ensure_ascii=False), flush=True)
    if args.dry_run:
        return 0

    args.out_dir.mkdir(parents=True, exist_ok=False)
    manifest_path = args.out_dir / "pipeline_qc.json"
    qc = {
        "status": "running", "protein": args.protein,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "sources": [{"path": str(f), "sha256": hashlib.sha256(f.read_bytes()).hexdigest()}
                    for f in inputs],
        "method": "existing complete GenBank extraction + exact percentages + V3 common ordering",
        "drop_globally_below": args.drop_globally_below,
        "html_panel_a": "interactive_3d" if args.structure_pdb else "static_image",
        "selected_validation": str(args.selected_tsv) if args.selected_tsv else None,
        "stages": [],
    }

    def save():
        manifest_path.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")

    save()
    try:
        for name, cmd in stages:
            entry = {"name": name, "argv": cmd, "status": "running",
                     "script_sha256": hashlib.sha256(Path(cmd[1]).read_bytes()).hexdigest()}
            qc["stages"].append(entry)
            save()
            print("Running " + name, flush=True)
            result = subprocess.run(cmd, check=False)
            entry["returncode"] = result.returncode
            entry["status"] = "complete" if result.returncode == 0 else "failed"
            if result.returncode:
                raise RuntimeError(name + " failed; inspect its stage QC and terminal output")
            save()
        output = args.out_dir / "html" / args.protein / (args.protein + "_cyclic_panels_residues.html")
        if not output.is_file() or output.stat().st_size == 0:
            raise RuntimeError("HTML stage returned without creating a nonempty HTML file")
        qc["html"] = str(output)
        qc["status"] = "complete"
        save()
        print("HTML: " + str(output))
        print("Run QC: " + str(manifest_path))
        return 0
    except (OSError, RuntimeError, KeyboardInterrupt) as exc:
        qc["status"] = "failed"
        qc["error"] = str(exc) or "Interrupted"
        if qc["stages"] and qc["stages"][-1]["status"] == "running":
            qc["stages"][-1]["status"] = "failed"
        save()
        print("ERROR: " + qc["error"], file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())