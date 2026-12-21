"""Plot a prescribed deposit separately from the particle-transport sweep."""

from pathlib import Path

from metrics import readtable
from visuals import cyan, gold, ink, plt, save


def plot():
    rows = readtable("results/plug.csv")
    fig, ax = plt.subplots(figsize=(10, 4.5))
    fig.subplots_adjust(0.1, 0.17, 0.94, 0.77)
    fig.text(
        0.085,
        0.87,
        "How much water gets through a filled bore?",
        fontsize=19,
        fontweight="bold",
    )
    for color, eps in zip([cyan, gold, "#bc9cff"], [0.35, 0.4, 0.45]):
        sel = [r for r in rows if float(r["porosity"]) == eps]
        ax.semilogx(
            [float(r["K_m2"]) for r in sel],
            [100 * float(r["ratio"]) for r in sel],
            "-o",
            color=color,
            label=f"{eps:.2f} porosity",
            lw=1.5,
        )
    ax.set(
        ylabel="Leak flow / open flow  (%)", xlabel="Kozeny–Carman permeability  (m²)"
    )
    ax.legend(frameon=False, labelcolor=ink, loc="upper left")
    ax.grid(axis="y", color="#2a4150")
    save(fig, "plug")
    values = [round(100 * float(r["ratio"]), 3) for r in rows]
    Path("results/plug.md").write_text(f"""## When is a porous model needed?

Once solids fill the wall thickness, the hydraulic resistance of the bed becomes a separate input. With a prescribed plug, the simulated discharge ranged from **{min(values):g}% to {max(values):g}% of the open flow** at the reference main speed. A patch exit counter cannot predict this resistance.

![Discharge through the filled bore versus bed permeability](results/figures/plug.png)

The [single-phase study](results/plug.csv) fills only the wall bore. I used `explicitPorositySource` with isotropic Darcy–Forchheimer resistance. Permeability follows Kozeny–Carman, K = dₚ² ε³ / [180 (1 − ε)²]. The inertial coefficient follows the [packed-bed Ergun term](https://neutrium.net/articles/fluid-flow/pressure-drop-through-a-packed-bed/), with the OpenFOAM half-factor included. Porosity spans 0.35 to 0.45. Grain size changes both terms, so permeability alone does not explain every difference. With only a few large grains across the bore the continuum assumption is particularly weak. These cases prescribe a bed and cannot tell us whether or when a seal forms.
""")


if __name__ == "__main__":
    plot()
