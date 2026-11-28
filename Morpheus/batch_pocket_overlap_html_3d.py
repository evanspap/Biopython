"""Run the existing GenBank pipeline with offline 3D panel A for one/all proteins.

Preflights the whole selection before starting. Refuses existing per-protein
output folders; stops on failure. --dry-run only prints commands, writes nothing.
"""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import sys
from pocket_overlap_structure_3d import DEFAULT_NGL


def main(argv=None):
    drive = Path('C:/') if os.name == 'nt' else Path('/mnt/c')
    owner = drive / 'Partners HealthCare Dropbox/Evangelos Papadopoulos'
    base = owner / 'MMSEGs Discussion/GeneDeepDives/Evangelos'
    models = base / 'AlphaFold_all_models/AlphaFold_all_models/Simple_name'
    p = argparse.ArgumentParser(description=__doc__)
    choice = p.add_mutually_exclusive_group(required=True)
    choice.add_argument('--protein', nargs='+', help='One or more gene symbols, e.g. AK2 EP300')
    choice.add_argument('--all', action='store_true', help='Discover all *.gb in --genbank-root')
    p.add_argument('--genbank-root', type=Path, default=base/'Genebank_Annotations/merge_AFB_Fpock_DGSite_ASpock_45nm/Fpockt')
    p.add_argument('--structure-pdb-root', type=Path, default=models)
    p.add_argument('--structure-image-root', type=Path, default=models/'images_FullAF02')
    p.add_argument('--selected-tsv', type=Path, default=owner/'LAB-Evan/Manuscript MMSEG pockets/Excel/combined_triple_pocket_analysis_20260720_v2_selected.tsv')
    p.add_argument('--out-root', type=Path, help='New output root; default separates single-protein and all-protein runs')
    p.add_argument('--ngl-js', type=Path, default=DEFAULT_NGL)
    p.add_argument('--drop-globally-below', type=float, default=50)
    p.add_argument('--dry-run', action='store_true')
    args = p.parse_args(argv)
    if not 0 <= args.drop_globally_below <= 100:
        p.error('Threshold must be between 0 and 100')
    proteins = sorted(f.stem for f in args.genbank_root.glob('*.gb')) if args.all else list(dict.fromkeys(args.protein))
    if not proteins or any(not protein.isalnum() for protein in proteins):
        p.error('No valid protein selection; check GenBank root and gene symbols')
    if args.out_root is None:
        label = proteins[0] if len(proteins) == 1 and not args.all else 'All'
        args.out_root = base / 'Figures' / f'Pocket_Overlap_{label}_Interactive3D_from_GenBank_v1'
    here = Path(__file__).resolve().parent
    pipeline = here/'pocket_overlap_html_from_genbank.py'
    required = [pipeline, args.ngl_js, args.selected_tsv,
                here/'pocket_overlap_cyclic_panels_explicit_image.py',
                here.parent/'Intersection_graphs/genbank_pairwise_overlap_complete_v2.py',
                here.parent/'Intersection_graphs/three_method_overlap_order_v3.py']
    jobs = []
    for protein in proteins:
        pdb = args.structure_pdb_root/(protein+'.pdb')
        image = args.structure_image_root/(protein+'.png')
        target = args.out_root/protein
        required += [args.genbank_root/(protein+'.gb'), pdb, image]
        if target.exists():
            p.error('Output already exists; choose a new --out-root or only remaining proteins: '+str(target))
        command = [sys.executable, str(pipeline), '--protein', protein,
                   '--genbank-root', str(args.genbank_root), '--structure-image', str(image),
                   '--structure-pdb', str(pdb), '--ngl-js', str(args.ngl_js),
                   '--selected-tsv', str(args.selected_tsv),
                   '--drop-globally-below', str(args.drop_globally_below), '--out-dir', str(target)]
        jobs.append((protein, command))
    missing = [str(f) for f in required if not f.is_file()]
    if missing:
        p.error('Missing input(s):\n'+'\n'.join(missing))
    print(f'Preflight passed: {len(jobs)} protein(s). Output root: {args.out_root}', flush=True)
    for protein, command in jobs:
        print(subprocess.list2cmdline(command) if os.name=='nt' else shlex.join(command), flush=True)
        if not args.dry_run:
            result = subprocess.run(command, check=False)
            if result.returncode:
                print('Stopped after failure for '+protein, file=sys.stderr)
                return result.returncode
    if args.dry_run:
        print('Dry run only: no stages executed and no output folders created.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
