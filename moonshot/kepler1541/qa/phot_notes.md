# Work log for the phot_* checks (so another agent can continue)

- Task: hostile referee of ../NOTE.md, light curves / depths / temperatures / UV only. NOTE.md, note.tex and note.pdf are not edited here.
- 24 Dec 2026, change of plan from the lead: the 1,500-word limit is gone (RNAAS closed to this kind of note, doi 10.3847/2515-5172/aeba86, per the lead).
  The systems become a full-length paper, so phot_check.md needs complete per-system tables and publication-quality figures with scripts.
- Downloads: SCRATCH/phot_qa (light curves, pixel data, ExoFOP files). Small keepers: .moonshot-local/phot_qa.

## Steps done
1. `phot_config.py` targets; `phot_list.py` MAST holdings; `phot_fetch.py` 159 light-curve files (all pipelines); `phot_exofop.py` observers' notes and tables.
2. Observers' notes read in full: TOI-5761 19.5/5.7 ppt are mid-transit depths of a limb-darkened model ((Rp/R*)^2 = 14.9/4.8); TOI-6493 15.5-3.2 ppt
   are (Rp/Rs)^2 from an MCMC (measured mid-transit depths 19.2/8.5/4.1/3.6). The note mixes the two. `phot_ground.py` refits the raw tables with a flat bottom.
