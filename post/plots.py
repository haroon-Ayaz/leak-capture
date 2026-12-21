from metrics import readtable
from visuals import cyan, gold, ink, muted, plt, save

colors = [cyan, gold, "#bc9cff", "#7ac5ff"]


def plots():
    rows = readtable("results/sweep.csv")
    for kind in ["diameter", "dimensionless"]:
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.1), sharey=True)
        fig.subplots_adjust(0.08, 0.22, 0.965, 0.76, wspace=0.12)
        title = (
            "Which particles reach the leak?"
            if kind == "diameter"
            else "Does capture collapse onto one curve?"
        )
        fig.text(0.075, 0.89, title, fontsize=21, fontweight="bold")
        for i, ax in enumerate(axes):
            ax.grid(axis="y", color="#2a4150", linewidth=0.6)
            ax.set_axisbelow(True)
            if kind == "diameter":
                ax.set_title(
                    ["Dilute feed", "Higher loading"][i],
                    loc="left",
                    fontweight="bold",
                    pad=12,
                )
                xfield = "um"
                data = [r for r in rows if r["load"] == ["low", "high"][i]]
                ax.set_xticks([50, 200, 500, 1000])
                ax.set_xlabel("Particle diameter  /  µm")
                ax.set_xlim(0, 1050)
            else:
                xfield = ["St", "velocity_ratio"][i]
                data = rows
                ax.set_xscale("log")
                ax.set_xlabel(
                    ["Hole Stokes number", "Leak velocity / main velocity"][i]
                )
                ax.set_title(
                    ["Colour by main speed", "Colour by diameter"][i],
                    loc="left",
                    fontweight="bold",
                    pad=12,
                )
            group = "um" if xfield == "velocity_ratio" else "u"
            for color, value in zip(colors, sorted({float(r[group]) for r in data})):
                series = [r for r in data if float(r[group]) == value]
                for j, load in enumerate(["low", "high"]):
                    part = sorted(
                        [r for r in series if r["load"] == load],
                        key=lambda r: float(r[xfield]),
                    )
                    if not part:
                        continue
                    x = [float(r[xfield]) for r in part]
                    y = [float(r["capture"]) * 100 for r in part]
                    error = [float(r["error_bar"]) * 100 for r in part]
                    legend = f"{value:g} " + ("µm" if group == "um" else "m/s")
                    ax.errorbar(
                        x,
                        y,
                        yerr=error,
                        fmt=["o", "s"][j],
                        ls="-" if kind == "diameter" else "none",
                        color=color,
                        mfc=color if not j else "#091824",
                        ms=6,
                        lw=1.55,
                        elinewidth=1.2,
                        capsize=4,
                        label=legend if j == 0 or kind == "diameter" else None,
                    )
            ax.legend(
                loc="upper center" if xfield == "velocity_ratio" else "upper right",
                frameon=False,
                fontsize=9,
                labelcolor=ink,
            )
        axes[0].set_ylabel("Capture  /  % of injected parcels")
        note = "Bars show the largest absolute change across the two seed repeats."
        if kind == "dimensionless":
            note += "    ●  Dilute      □  Higher loading"
        fig.text(0.075, 0.055, note, fontsize=9, color=muted)
        save(fig, kind)


if __name__ == "__main__":
    plots()
