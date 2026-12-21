## When is a porous model needed?

Once solids fill the wall thickness, the hydraulic resistance of the bed becomes a separate input. With a prescribed plug, the simulated discharge ranged from **0.292% to 10.353% of the open flow** at the reference main speed. A patch exit counter cannot predict this resistance.

![Discharge through the filled bore versus bed permeability](results/figures/plug.png)

The [single-phase study](results/plug.csv) fills only the wall bore. I used `explicitPorositySource` with isotropic Darcy–Forchheimer resistance. Permeability follows Kozeny–Carman, K = dₚ² ε³ / [180 (1 − ε)²]. The inertial coefficient follows the [packed-bed Ergun term](https://neutrium.net/articles/fluid-flow/pressure-drop-through-a-packed-bed/), with the OpenFOAM half-factor included. Porosity spans 0.35 to 0.45. Grain size changes both terms, so permeability alone does not explain every difference. With only a few large grains across the bore the continuum assumption is particularly weak. These cases prescribe a bed and cannot tell us whether or when a seal forms.
