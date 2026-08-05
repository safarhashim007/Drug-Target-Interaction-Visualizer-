# Known Limitations — v1.0.0

## Computational & Modeling Scope

1. **Explicit Solvent Molecular Dynamics**: Trajectory simulations use classical OpenMM and forcefield approximations; ultra-long microsecond trajectories require dedicated GPU cluster dispatch.
2. **Static Receptor Conformational Docking**: Receptor backbone remains rigid during AutoDock Vina grid docking; flexible side-chain ensemble docking will be introduced in v1.1.0.
3. **Machine Learning Model Scope**: ESOL and BBB models are trained on MoleculeNet benchmark sets (TDC); specialized organ-specific toxicity models require additional domain-specific datasets.
