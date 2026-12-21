# New species: unnamed archaea with complete public genomes

**Question:** which archaeal species have an excellent public genome but no name, so that Julian could describe
and name them under the SeqCode (the code for prokaryotes named from genome sequences)?

## Funnel (all scripts in this folder; GTDB release R232, April 2026)

| Step | Script | Count |
|---|---|---|
| GTDB R232 archaeal species | `select_archaea.py` | 10,122 |
| Placeholder species name (GTDB "sp" + digits) | | 9,074 |
| Type-material quality: CheckM2 ≥ 98%, contamination ≤ 1%, 5S+16S+23S, ≥ 18 tRNA, ≤ 5 contigs | | 115 |
| No genome in cluster registered in the SeqCode Registry, no binomial among NCBI names | `shortlist.py` | 109 |
| No genome in GTDB r214, so outside both Pallen et al. Candidatus naming batches | `post_r214.py` | **63** |
| Recovered by Wellcome Sanger Aquatic Symbiosis Genomics (ASG) from animal or ciliate hosts | `hosts.py` | **35** |

**Excluded:**
- Cultured isolates (Shenzhen, Qingdao, Moscow and similar labs): the labs that grew them will name them.
- Aalborg MiDAS genomes: that project names its own taxa.

## Prior-art checks
- **Pallen, Rodriguez-R & Alikhan.** They named all of GTDB R202/R207 (IJSEM 2022, doi:10.1099/ijsem.0.005482) and r214
  (zenodo 10810026). The first lead, GW2011-AR10, turned out to be *Ca.* Lagufarcha urafana in their r214 file, so it was dropped.
  No later batch (r220, r226 or r232) was found on Zenodo or the web.
- **SeqCode Registry:** all 1,955 registered type genomes were downloaded; none falls in a candidate cluster.
  - GTDB genus VYCS01 = *Nitrosokoinonia* (valid SeqCode, Glasl et al. 2024, type genome GCA_009843815). The two
    VYCS01 candidates would be new species of *Nitrosokoinonia*.
- **Literature:** PMC full-text searches, plus the host genome notes in Wellcome Open Research (only 3 of about 30 hosts have
  one, and none names its archaea).
  - Glasl … Wagner 2026 (Sci. Adv., PMC13552627) uses ASG sponge data but proposes no new names.
  - The Vienna (Wagner) group is active on sponge ammonia-oxidizing archaea, so the sponge candidates are the most contested.
- **Independent species check** (`ani_check.py`, skani): all 26 Nitrosopumilaceae candidates are below 95% ANI to all 30
  named species of the family and to each other (maximum 93.7%). GTDB's species assignments hold.
- **Data policy:** Sanger Darwin Tree of Life data are "released freely for reuse for any purpose", with citation
  expected. Planned large-scale analyses should contact contact@darwintreeoflife.org (Sanger Data Sharing
  Policy, March 2023, annex).

## Candidate list
`data/sanger_candidates_hosts.csv` lists all 35, with host, location and ToLID. Groups:
- 24 sponge-associated ammonia oxidizers.
- 2 from the jellyfish *Cotylorhiza tuberculata*.
- 2 from the peanut worm *Themiste lageniformis*.
- 1 from the sea mouse *Aphrodita longipalpa*.
- 1 from the glass-sponge relative *Chondrocladia*.
- 7 methanogens living inside anaerobic ciliates (*Metopus*, *Trimyema*, *Plagiopyla*, *Anaerocyclidium*).

## Recommended route (Julian acts; nothing has been submitted)
1. Start with the two jellyfish species (`PROTOLOGUE.md`). They are outside the busy sponge field, and both genomes have
   NCBI RefSeq annotation.
2. Email the ASG team (contact@darwintreeoflife.org) as a courtesy before publishing, and offer co-authorship.
3. Publish in a peer-reviewed journal: SeqCode names need effective publication. Short descriptions of new taxa
   appear in, for example, *Systematic and Applied Microbiology*, *Archives of Microbiology* and *Antonie van
   Leeuwenhoek*; check each journal's fees and SeqCode policy.
4. Register the names and type genomes at registry.seqco.de, which gives priority when the DOI is entered.
   A SeqCode curator checks the grammar of the Latin names; ask a microbiologist to review first.

## Prior-art re-check (21 Dec 2026, second pass)
- **GTDB R232:** both type genomes are singleton species clusters (`s__Nitrosopumilus sp965262695`,
  `s__Nitrosopumilus sp965263415`). No other genome is in either cluster, and the NCBI organism name is
  "Nitrosopumilus sp.".
- **LPSN** (`lpsn.dsmz.de/genus/nitrosopumilus`): 7 child species (adriaticus, cobalaminigenes, maritimus, oxyclinae,
  piranensis, ureiphilus, zosterae). Neither *cotylorhizae* nor *medusicola* appears.
- **Literature:** the only *Cotylorhiza tuberculata* microbiome names are bacterial (Viver et al. 2017:
  *Ca.* Syngnamydia medusae, *Ca.* Medusoplasma mediterranei, *Ca.* Tenacibaculum medusae). No jellyfish
  *Nitrosopumilus* has been named.
- **SeqCode Registry** names in *Nitrosopumilus*: adriaticus, brisbanensis, cobalaminigenes, maritimus, oxyclinae,
  piranensis, salarius, ureiphilus, zosterae, "koreensis", "sediminis" and "catalinensis". "Catalinensis" is
  *Ca.* Nitrosomarinus catalinensis, GCA_002156965.1, a pelagic strain in another genus. All of these have genomes in
  GTDB, so the skani check already compared against them (< 95% ANI).
- **One open flag:** a private draft "*Nitrosopumilus chromitolerans*" (registry ID 49894, beside two other private IDs
  49892–49893) is being prepared by another group. Its type genome and publication are hidden. The epithet suggests a
  chromium-tolerant culture rather than a jellyfish metagenome, but it can't be verified. **Before submitting, sign in
  to the registry or ask the curators whether its type genome is at ≥ 95% ANI to GCA_965262695.1 or GCA_965263415.1.**
