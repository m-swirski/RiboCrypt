# Species pairing: collection <-> merged track (2026-12-07)

Every species has (up to) two app-level data sources:

- **collection** `all_samples-<Organism>`: every library, used by Select and the collection levels;
- **merged track** `all_merged-<Organism>`: the main merged master (never an inhibitor / modality split such as
  `all_merged-Homo_sapiens_CHX`), used by Single locus > Tracks and Translons.

`rc_species_pairing(organism, experiments)` (R/species_pairing.R) returns the pair for one organism
(`collection`, `merged`, `translons`, `status` = paired / collection_only / merged_only / none, a fallback `message`,
`enabled`, and the `pages` table below). `rc_species_pairings()` builds the table for all organisms once at app start
(`RiboCrypt_app()`, from `all_exp` + `all_exp_meta`).

**Home wheel (2026-12-08).** A species click opens Single locus > Tracks on the merged track (default gene drawn on
arrival) and requests the collection without opening Select (`rc_home_click_target()`); a collection without a merged
track opens Select.

**One species state.** `v2$species` (rc_app_v2_state) is the app's species. Writers: Home wheel, Select's collection
(dropdown / share link `collection=`), Tracks' experiment (`browser-dff`, any experiment of another organism), Translons
("Load" or atlas click). Followers (`rc_species_sync_server()`): Select opens the paired collection without switching
tab, Tracks switches to the paired merged track (default gene: the ATF4 ortholog, GCN4 in yeast, else the first gene),
Translons' species select follows (a loaded table is reloaded), the navbar search uses the merged gene list (the
collection's when the species has no merged track). Loops are cut by equality guards and 30 s "pending" targets
(`v2$species_pending`), so a late event of the old species does not undo a switch. One-sided species: the missing
side keeps its current species and a notification says so.

**Off switch.** On by default. `RiboCrypt_app(browser_options = c(species_pairing = "FALSE"))` (wins) or
`options(RiboCrypt.species_pairing = FALSE)`: no shared species state (the wheel still opens Tracks on the merged track and requests the collection).

| Page | Source |
| --- | --- |
| Home species wheel | writer |
| Select (UMAP / table) | collection (writer too) |
| Heatmap (MegaBrowser) | collection (switches when opened) |
| Meta-loci, Global / Differential, Codon atlas, Stop codons, Start codons, Ortholog, Gene card, QC | collection |
| Single locus > Tracks | merged (writer too) |
| Translons | merged (translon table; writer on Load / atlas click) |
| Navbar search | merged gene list (collection's if no merged track) |
| Context bar | both (library count: collection; gene symbols: merged) |
| Share links | both (levels: `collection=`; Tracks: `dff=<merged>`) |

The same table is `rc_species_pairing_pages()`. Tests: `tests/testthat/test_species_pairing.R` (unit + testServer sync).
