Question | Can the TIC 282168160 observing window alone make the two period candidates hard to distinguish?

Evidence | [33,280 local recovery trials](../south_alias/README.md) at 19 fixed clean visits. With 15 km/s extra scatter the wrong period neighborhood wins 3/8,448 or 11/8,448 times, depending on the injected orbit. With 25 km/s the rates rise to 3.19% and 3.86%. The real measurements fit both candidate models poorly.

Check | Run `python discovery/south_alias/audit.py`. It checked all 66 batches and repeated eight hard fits with more starting phases, finding no reversals. A heavy-tail error model shrinks the long-period advantage from 4.87 to 1.04 score units with four degrees of freedom and fitted scatter.

Decision | No corrected period. The conditional simulations suggest testing velocity quality and model mismatch before adopting a sampling alias. Selection of the rival period from the data precludes a blind significance claim.

Next | Revisit if an independently measured velocity near maximal model separation becomes available. Preserve the two predictions and the case for variable photometric modulation.
