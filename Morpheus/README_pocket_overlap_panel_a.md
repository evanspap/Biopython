# Four-panel AK2 residue explorer

`pocket_overlap_panel_a.py` and `pocket_overlap_panel_a_template.html` must remain together.
The script generates a self-contained HTML and a single-page PDF. No hyperlink actions,
external URLs, or appendix pages are generated. Original figures are not changed.

Both formats show structure in A, AutoSite–DoGSite in B, FPocket–DoGSite in C,
and AutoSite–FPocket in D. Three text rows are placed below the structure.
The rows use one-letter amino-acid codes and 1-based merged GenBank coordinates.
Parentheses contain the triple intersection of the selected pockets; the remaining
residues follow the bracket. Pairwise intersection residues are reported separately.
If the third method is absent, parentheses contain the pairwise intersection.

For every hovered pair, the third pocket is selected from retained pockets by maximum
mean percentage overlap to that pair. Ties: summed pair shared counts, triple count,
then pocket identifier. A third pocket with zero overlap can still be selected when
all candidates score zero; this is not evidence of three-method agreement.
Percent = 100 × intersection count / min(pocket sizes). 100% indicates containment.

HTML supports a pinned selection and crosshairs following pocket IDs across panels.
The PDF embeds Acrobat JavaScript mouse-enter/mouse-up actions to update panel A
and draw cell-aligned row/column outlines. It requires compatible PDF JavaScript;
Chrome/VS Code support is not promised. No arbitrary-pointer crosshair is claimed.
Long PDF residue text uses auto-sized multiline fields; the HTML rows can scroll.
Viewer behavior, text readability and the mouse actions still need acceptance testing.

## Ordering choices

`--ordering common` (default) keeps existing V3 orders exactly. Conflicting pairwise
matches can leave diagonal gaps. No data or ordering algorithm is changed.

`--ordering panelwise` is an explicit alternative visual methodology. For each panel,
independent Hungarian assignment first maximizes the number of >=50% matches, then
the number of positive matches, then the sum of percentages (precision 1e-10 percentage
points), then summed pairwise shared counts. Matching uses exact integer weights;
counts cannot outweigh percentages. Dummy nodes handle rectangular matrices.
Selected positive edges are sorted by descending percentage, count and IDs into a
contiguous diagonal prefix. Unmatched rows/columns follow, sorted by maximum pair
percentage and ID. This does NOT preserve a common method axis between panels.
All cells, residues and percentages are kept unchanged; off-diagonal edges are not
removed or moved independently of their row/column. One-to-many edges necessarily
remain off diagonal. This is not a simultaneous three-way ordering optimization.
The exported display_orders.tsv records all resulting axes.

The script refuses existing output directories and validates complete source matrices
against residue sets. Its source was syntax-checked only; no exporter was run for this
revision. Refer to the user-selected ordering before using the result in Methods.
