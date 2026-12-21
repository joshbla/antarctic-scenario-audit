# Can a distance test miss geological convergence?

**Case to check: Iberia and Europe.** The Bay of Biscay and Pyrenees provide an example of contraction following extension. The geological record tests a different quantity from the [continental distance experiment](cohorts.md). A ridge can shut down or jump to another axis without shortening the basin. Rotation can also bring one pair of points closer while separating another.

## Evidence from primary abstracts

- [Madarieta-Txurruka et al.](https://doi.org/10.1029/2025JB031754) describe mantle exhumation, a short-lived ridge and subsequent inversion. [Mouthereau et al.](https://doi.org/10.1002/2014TC003663) infer subduction of a hyperextended domain around 83 Ma and a minimum of about 90 km of crustal shortening across the central Pyrenees.
- [Ruiz et al.](https://www.sciencedirect.com/science/article/abs/pii/S0040195117302901) interpret seismic observations as Biscay crust indenting Iberian crust. The variation along strike and the presence of transitional crust complicate comparison to a wide ocean basin.

These interpretations give a reason to look for shortening. They do not establish how much of it a particular pair of continental markers must record. The full papers and possible reuse of constraints in the reconstruction remain unchecked.

## Diagnostic added after the inventory

[Calculation](../../src/antarctic_drift/cohorts.py) on the same [Matthews archive](../../data/SOURCES.md#reconstruction-proxies). At 90 Ma a `BayoFBiscay` mid-ocean ridge separates IDs 304 and 301. At 80 Ma the resolved `MOR-IB-EUR` instead separates 304 and 317 (Porcupine), and a `Pyrenean Subduction clean` segment separates 304 and 301. Inspect names and adjacent IDs in `resolve_topologies` at each age. Iberia–Eurasia therefore never enters the main ridge sample at the chosen origins.

For the same four Iberia–Eurasia marker pairs used throughout this diagnostic, separation changes from 90 to 80 Ma range from **−9 to +20 km**. From 80 to 70 Ma they span **−54 to −48 km**. From 70 to 60 Ma the range is **−4 to 0 km**. The last two intervals fail the requirement of more than 50 km of shortening in each interval for every marker pair. This illustrates how the screen can miss slow or local convergence. The screened result cannot rule out reversal in nature.

**Inference.** An independent quantitative comparison would need marker pairs nearer the margins, projection onto the restored section direction, consistent ages, and allowance for distributed deformation. Treat the geological case as a sensitivity check until those conditions and source independence are verified.
