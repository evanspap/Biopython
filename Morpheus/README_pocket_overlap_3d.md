# Offline 3D panel A for pocket overlap HTML

The original GenBank extraction, selected-TSV checks, exact percentages, V3
ordering, and overlap data are retained. `--structure-pdb` enables the same NGL
viewer as the AK2 trial. Without that option the old static-image behavior remains.
NGL and the PDB are embedded in each HTML: no server or internet is required.
The browser needs WebGL. The B-factor field is interpreted as AlphaFold pLDDT.
There are no pocket meshes or heatmap-to-structure links yet.

## WSL commands

```bash
cd "/mnt/h/My Drive/VSCode_Github/BioPython/Morpheus"
# Check all inputs and print commands only; writes no outputs:
bash run_mmseg_html_3d.sh --all --dry-run
# Generate AK2 only:
bash run_mmseg_html_3d.sh --protein AK2
# Or generate all proteins in the merged GenBank directory:
bash run_mmseg_html_3d.sh --all
```

The launcher uses `$HOME/.venvs/mmseg-overlap-v2/bin/python`, the existing
analysis environment. Override with `MMSEG_PYTHON=/path/to/venv/bin/python`.
The scripts resolve their location relative to themselves, not a hard-coded G/H
drive. Adjust `/mnt/h` above if Google Drive is mounted elsewhere in WSL.

Under the existing Evangelos/Figures directory, default output roots are:

- Single AK2: `Pocket_Overlap_AK2_Interactive3D_from_GenBank_v1`
- All proteins: `Pocket_Overlap_All_Interactive3D_from_GenBank_v1`

Within either root, AK2's HTML is `AK2/html/AK2/AK2_cyclic_panels_residues.html`.
Use `--out-root /path/to/new/folder` for another run. Existing protein folders are
refused, never overwritten; the batch stops on first failure. There is no automatic
resume. To continue, choose only remaining proteins (`--protein GENE1 GENE2`).

## Inputs and direct pipeline use

`batch_pocket_overlap_html_3d.py` accepts `--genbank-root`, `--structure-pdb-root`,
`--structure-image-root`, `--selected-tsv`, `--ngl-js`, `--out-root` and
`--drop-globally-below` (default 50). Run it with the same analysis Python on
Windows or Linux; its data defaults adapt to C:/ versus /mnt/c.

To upgrade a previous single-protein command for
`pocket_overlap_html_from_genbank.py`, add:

```text
--structure-pdb /path/to/Simple_name/GENE.pdb
```

Keep the existing `--structure-image`: the current shared loader still reads the
PNG, and direct renderer PDF output uses it. The HTML panel uses the PDB. The
batch always requests HTML-only output. The result filename stays unchanged;
use the new output directory to distinguish it from static versions.

QC records PDB and NGL SHA-256 hashes and the panel A mode. PNG/GenBank/selected
TSV hashes continue to be recorded. The pinned library is stored in `vendor/`.

Validation during implementation: Python syntax, 3D argument forwarding,
legacy argument behavior, and input-only dry-run for all 116 proteins. No
extraction, ordering, HTML rendering or batch generation was executed.
