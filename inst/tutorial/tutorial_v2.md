# RiboCrypt tutorial

RiboCrypt shows ribosome profiling (Ribo-seq) and RNA-seq of thousands of public libraries. The app works in one
direction: choose libraries in **Select**, then look at them at one of the levels below. Every example link opens
the app in that state; the "Copy link" button on each level makes the same kind of link for your own view.
New here? The [Showcase](#showcase) at the end of this page opens published results as ready-made views, and
[Atlas in numbers](#census) shows what the atlas contains.

## Start with a question

Five short recipes. Each link opens the app in the state of its last step.

1. **Is my gene translated in a tissue, and does it have a uORF?** Search the gene in the box of the bar (or on
   Home). In Select, set Compare By = Tissue and Group A = liver (or open "Advanced", "Make groups" > Filter, keep
   Tissue = liver and press "Use as selection"). Read the Heatmap: one row per library; then
   look for its uORFs in Translons. [ATF4 heatmap, all human libraries](?level=single_locus&mode=heatmap&locus=ENST00000337304&collection=all_samples-Homo_sapiens)
2. **Do two conditions or inhibitors differ?** In Select, filter Inhibitor and split into groups by it. Open
   Meta-loci (start codons) to compare the groups. Open Global, tab Differential, and keep "within study" on.
   [Start codons per library](?level=meta_loci&locus_set=stored%3ATIS)
3. **What supports this translon?** Search its pep ID. Read the card: in-frame share, start-site support,
   conservation. Open it in Tracks with the card button; "Back to Translon card" returns.
   [Card of pep1](?level=translons&organism=Homo%20sapiens&translon=pep1)
4. **Is this library good?** Search the Run. Read the grade and its reasons. Press "Open study" to compare it
   with the other libraries of its study. [QC of SRR14421803](?level=qc&run=SRR14421803)
5. **I got a link on my phone.** The bar under the menu shows species : selection and the gene. Change the gene
   in the search box. "Copy link" sends your own view on. [A shared track view](?level=single_locus&mode=tracks&locus=ENST00000337304)

## Select

Select is the start of every analysis. Pick an organism: its libraries are drawn as a UMAP (one dot per library,
coloured by tissue, cell line, inhibitor or study) next to a table. Build a subset by lasso in the UMAP, by
filtering the table, by pasting Runs, or by splitting on a metadata column (for example control / stress). The
summary shows libraries and studies per group and warns when a group comes from one study only. Press a level
button (Single locus, Meta-loci, Global) to open it with this subset; without a subset all libraries are used.
On the Home page, clicking a species in the tree opens its merged track in Single locus (Tracks / Heatmap) and
sets the species here, so Select shows its libraries when you open it.

- [Human libraries](?collection=all_samples-Homo_sapiens)
- [Yeast libraries](?collection=all_samples-Saccharomyces_cerevisiae)

## Single locus

One gene, transcript or region, on one page (menu **Single locus > Tracks / Heatmap**) with two plot modes (the
switch on top; the gene and isoform stay when you switch). The **Heatmap** (MegaBrowser) draws every library of the selection as a row (read
position on x), clustered or grouped by your selection, with the mean profile per group on top and the gene model
below. Settings: normalisation (max per library, share of region, CPM, z-score), bin width, frame colours. Click a
row to open that library in **Tracks** (the track browser), which shows P-site coverage in three frame colours
with the sequence, ORFs and predicted translons. **Ortholog** lines up the same gene in other species on one
codon axis. A small heatmap draws by itself; a large one asks first and says how long it takes.

- [ATF4 in the Heatmap](?level=single_locus&target=megabrowser&locus=ENST00000337304&collection=all_samples-Homo_sapiens)
- [ATF4 in Tracks](?level=single_locus&target=browser&locus=ENST00000337304)
- [XBP1 across species](?level=single_locus&target=ortholog&locus=ENSG00000100219)

## Meta-loci

One page with three views (the switch on top). **Coverage around landmarks**: many loci aligned on one anchor
and averaged per library. **Stop codons and readthrough**: each stop codon with its +4 context, per library.
**Start codons**: AUG and near-cognate starts, with initiation-inhibitor libraries kept apart. For coverage, choose a locus set: a stored motif table (start codon
TIS, stop codon TTS, Pro-Pro pauses), an annotation class (for example uORFs), codons, or your own regions. The
tabs show a heatmap of libraries, groups side by side with a difference track, merged profiles per group, frame
share, and the single loci as rows; clicking a locus opens it in the MegaBrowser with the same subset. The peak
score of every library becomes a metric in Global.

- [Start codons (TIS)](?level=meta_loci&locus_set=stored%3ATIS)
- [Stop codons (TTS)](?level=meta_loci&locus_set=stored%3ATTS)
- [uORF starts](?level=meta_loci&locus_set=annotation%3AuORF&anchor=start)

## Global / differential

One number per library over the whole transcriptome: pause scores (for example Pro-Pro or stop codon), frame
share, region shares and gene-set scores. Plot any two metrics against each other, coloured by group; a lasso
selection can be sent back to Select as a new subset. The Differential tab compares a reference group with
another (within a study when possible) for metrics and genes. Differential expression and the **Codon atlas** are
in the same menu; Translation there is a collaborator page (custom access: it needs an access code), the public
alternative is the Differential tab. The **Codon atlas** shows relative codon dwell times at the A, P and E sites from one model
per library, as a genetic-code table, per amino acid, between subset groups (with the study as the unit),
across species and for single libraries.

- [Codon atlas](?level=codon_atlas)

- [Global metrics](?level=global)
- [Global metrics, human collection](?level=global&collection=all_samples-Homo_sapiens)

## Translons

Translons are translated open reading frames found in the merged Ribo-seq of each species. The **Atlas** compares
species by class (uORF, dORF, NTE, lncRNA ORF, ...), length and start codon. The **Table** filters one species by
class, start codon, length, biotype and scores, with plots that follow the filter. Click a row for its **card**:
coordinates, sequence, evidence, start-site support from initiation-inhibitor libraries, conservation and buttons
that open the translon in Tracks, Heatmap, Meta-loci or Ortholog. **Downloads** gives CSV and Excel.

- [Translon atlas, all species](?level=translons)
- [Human translon table](?level=translons&organism=Homo%20sapiens)
- [Card of one human uORF](?level=translons&organism=Homo%20sapiens&translon=pep1)

## QC

Quality of every library from stored products, nothing recomputed. **Library**: a grade (A to D, with the reasons),
frame share per read length, read-length distribution with P-site offsets, start and stop codon profiles, mapping
funnel and flags; every panel shows the study and collection range for comparison. **Study**: all libraries of a
study, with outliers. **Collection**: distributions per organism and a scatter of two metrics whose lasso
selection can be sent to Select. Without a chosen Run the page shows an example library. RNA-seq libraries are
not graded.

- [One human library](?level=qc&run=SRR14421803)
- [All libraries of one study](?level=qc&study=PRJNA727298-homo_sapiens)
- [Collection overview](?level=qc)

## Share a view

"Copy link" (top right of each level, in Select and in the track view) copies a link that reopens the view:
level, gene or locus set, collection and selection (large selections are stored for the current session only).
Links are relative to the site, so they work on any RiboCrypt server; the address bar always holds the link of the
current view, and the browser's Back button returns to the previous page. The search box (in the bar, and on Home)
takes a gene, a translon (pep ID), a study (GSE, PRJNA) or a Run and opens the matching page. In Data, click a
table row for "Open in ..." actions.

- [A study in Data](?level=data&study=PRJNA231536)
- [A Run in Data](?level=data&run=SRR1049093)
- [Select with the human libraries](?level=select&collection=all_samples-Homo_sapiens)

## Glossary

- **Library**: one sequencing run (Run id SRR / ERR / DRR) of one sample.
- **Selection**: the libraries you chose in Select; every page uses it. Without one, all libraries of the species.
- **Group**: a named part of the selection (for example control and stress); groups are compared.
- **P-site**: the codon position of the ribosome assigned to a read after shifting by the offset of its length.
- **Frame**: position of a P-site within the codon (0, 1, 2); translated regions have most P-sites in frame 0.
- **CPM**: counts per million reads mapped to mRNA genes of that library.
- **Translon**: a translated open reading frame predicted from Ribo-seq (uORF, dORF, lncRNA ORF, ...).
- **TI library**: Ribo-seq with an initiation inhibitor (harringtonine, lactimidomycin); reads pile up on start codons.
- **Grade**: QC class A to D of a Ribo-seq library from periodicity, depth and start-codon peak, with the reasons.
