"""Plotting functions for RubinsForge analysis."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
import seaborn as sns

def _truncated_cmap(name):
    cmap = plt.colormaps[name].resampled(256)
    return LinearSegmentedColormap.from_list(name + "_trimmed", cmap(np.linspace(0.2, 1.0, 256)))

my_cmap_g = _truncated_cmap("Greens")
my_cmap_b = _truncated_cmap("Blues")
my_cmap_r = _truncated_cmap("Reds")

def circular_mean_deg(values):
        vals = pd.to_numeric(values, errors="coerce").dropna().to_numpy(dtype=float)
        if len(vals) == 0:
            return np.nan

        radians = np.deg2rad(vals)
        s = np.mean(np.sin(radians))
        c = np.mean(np.cos(radians))

        if np.isclose(s, 0.0) and np.isclose(c, 0.0):
            return np.nan

        return float((np.degrees(np.arctan2(s, c)) + 360.0) % 360.0)


def color_from_fraction(frac):
        if pd.isna(frac):
            return "gray"
        if frac >= 1.0:
            return "red"
        if frac >= 0.5:
            return "orange"
        if frac > 0.0:
            return "yellow"
        return "green"


def marker_from_days(n_days):
    if n_days == 2:
        return "o"
    if n_days == 3:
        return "s"
    return "^"


def plot_contaminated_targets_map(
        contaminated_targets_df,
        background_targets_df=None,
        ax=None,
        figsize=(10, 6),
        k=1.0,
        scale="linear"
    ):
        """
        Plot contaminated targets on the sky in RA/Dec.
        Marker shape encodes n_contaminated_visits:
        1 -> circle
        2 -> triangle
        3 -> square
        Marker color encodes the ratio:
        n_nights_sunlit_contaminated / n_nights_total
        with a continuous colormap and colorbar.

        Optional: background_targets_df draws all observed targets
        as small gray circles behind contamination markers.
        """
        df = contaminated_targets_df.copy()
        required = {"target_name", "ra", "dec", "n_contaminated_visits", "n_nights_total", "n_nights_sunlit_contaminated"}
        missing = sorted(required - set(df.columns))
        if missing:
            raise KeyError(f"Missing required columns: {missing}")

        df = df.dropna(subset=["ra", "dec"]).copy()

        scale = str(scale).lower()
        if scale not in {"linear", "log"}:
            raise ValueError("scale must be either 'linear' or 'log'")

        # Guard against zero total nights.
        df["sunlit_fraction"] = (
            pd.to_numeric(df["n_nights_sunlit_contaminated"], errors="coerce")
            / pd.to_numeric(df["n_nights_total"], errors="coerce").replace(0, np.nan)
        )

        if scale == "log":
            positive_fractions = df.loc[
                np.isfinite(df["sunlit_fraction"])
                & (df["sunlit_fraction"] > 0),
                "sunlit_fraction",
            ]
            if positive_fractions.empty:
                raise ValueError(
                    "Log color scale requires at least one positive sunlit fraction"
                )

            vmax = float(positive_fractions.max())
            vmin = float(positive_fractions.min())
            if vmin == vmax:
                vmin /= 10.0
            color_norm = LogNorm(vmin=vmin, vmax=vmax)
            color_map = plt.colormaps["viridis"].copy()
            color_map.set_bad("lightgray")
        else:
            color_norm = Normalize(vmin=0, vmax=1)
            color_map = "viridis"

        if ax is None:
            fig, ax = plt.subplots(figsize=figsize)
        else:
            fig = ax.figure

        # Background layer: all targets ever observed

        if background_targets_df is not None:
            bg = background_targets_df.copy()
            ra_col = "target_ra" if "target_ra" in bg.columns else ("ra" if "ra" in bg.columns else None)
            dec_col = "target_dec" if "target_dec" in bg.columns else ("dec" if "dec" in bg.columns else None)

            if ra_col is not None and dec_col is not None:
                bg_ra = pd.to_numeric(bg[ra_col], errors="coerce")
                bg_dec = pd.to_numeric(bg[dec_col], errors="coerce")
                bg_valid = bg_ra.notna() & bg_dec.notna()
                if bg_valid.any():
                    ax.scatter(
                        bg_ra[bg_valid],
                        bg_dec[bg_valid],
                        s=8,
                        marker="o",
                        c="lightgray",
                        edgecolors="none",
                        alpha=0.45,
                        label="all observed targets",
                        zorder=1,
                    )

        marker_map = {
            1: "o",
            2: "^",
            3: "s",
            4: "D",
            5: "P",
        }

        size_map = {
            1: 20*k,
            2: 30*k,
            3: 40*k,
            4: 50*k,
        }

        # Plot each target with its marker shape and color.
        sc = None
        for n_visits in sorted(df["n_contaminated_visits"].dropna().unique().astype(int)):
            subset = df[df["n_contaminated_visits"] == n_visits].copy()
            if subset.empty:
                continue

            marker = marker_map.get(int(n_visits), "X")
            size = size_map.get(int(n_visits), 100)

            # subset["sunlit_fraction"] = subset["sunlit_fraction"][subset["sunlit_fraction"]>0]  # Avoid log(0) issues
            sc = ax.scatter(
                subset["ra"],
                subset["dec"],
                c=subset["sunlit_fraction"],
                cmap=color_map,
                norm=color_norm,
                s=size,
                marker=marker,
                edgecolors="black",
                linewidths=0.4,
                alpha=0.85,
                label=f"{n_visits} contaminated visit(s)",
                zorder=2,
            )

        ax.set_xlabel("RA [deg]")
        ax.set_ylabel("Dec [deg]")
        # ax.set_title("Contaminated targets in RA/Dec")
        ax.grid(True, alpha=0.25)

        # Optional legend for marker types
        handles = []
        labels = []
        for n_visits in [1, 2, 3, 4]:
            marker = marker_map.get(n_visits)
            handle = Line2D(
                [0], [0],
                marker=marker,
                linestyle="None",
                markersize=8,
                markerfacecolor="none",
                markeredgecolor="black",
                markeredgewidth=1.0,
            )
            handles.append(handle)
            labels.append(f"{n_visits} contaminated visit(s)")

        bg_handle = Line2D(
            [0], [0],
            marker="o",
            linestyle="None",
            markersize=6,
            markerfacecolor="lightgray",
            markeredgecolor="none",
        )

        ax.legend(
            handles=[bg_handle, *handles],
            labels=["all observed targets", *labels],
            loc="upper right",
            frameon=False,
        )

        if sc is not None: 
            fig.colorbar(sc, ax=ax, label="Sunlit contaminated nights / processed nights")

        return ax


def plot_contamination_heatmaps(contamination_targets_df, figsize=(10, 4), plot_dir=None):
    """
    Parameters
    ----------
    contamination_targets_df : pd.DataFrame
        DataFrame with at least:
        - ra
        - dec
        - n_nights_contaminated
        - n_nights_total
        - n_nights_sunlit_contaminated
    """
    if plot_dir is None:
        raise ValueError("Pass plot_dir explicitly")
    plot_dir = Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)
    df = contamination_targets_df.copy()
    df = df.dropna(subset=["ra", "dec"]).copy()

    # Normalize RA into [0, 360)
    df["ra_plot"] = (pd.to_numeric(df["ra"], errors="coerce") + 360.0) % 360.0
    df["dec_plot"] = pd.to_numeric(df["dec"], errors="coerce")

    df["n_nights_contaminated"] = pd.to_numeric(
        df.get("n_nights_contaminated", pd.Series(0, index=df.index)),
        errors="coerce"
    ).fillna(0)

    df["n_nights_total"] = pd.to_numeric(df.get("n_nights_total", pd.Series(0, index=df.index)),
                                        errors="coerce").fillna(0)
    df["n_nights_sunlit_contaminated"] = pd.to_numeric(
        df.get("n_nights_sunlit_contaminated", pd.Series(0, index=df.index)),
        errors="coerce"
    ).fillna(0)
    # Guard against zero total nights.
    df["sunlit_fraction"] = (
        pd.to_numeric(df["n_nights_sunlit_contaminated"], errors="coerce")
        / pd.to_numeric(df["n_nights_total"], errors="coerce").replace(0, np.nan)
    )
    fig, axes = plt.subplots(1, 2, figsize=figsize, sharey=True)

    # 1) Mean contaminated-night count
    hb1 = axes[0].hexbin(
        df["ra_plot"],
        df["dec_plot"],
        C=df["n_nights_contaminated"],
        reduce_C_function=np.mean,
        gridsize=30,
        cmap="viridis",
        mincnt=1,
        linewidths=0.2,
    )
    axes[0].set_xlim(0, 360)
    axes[0].set_ylim(-65, 25)
    axes[0].set_xlabel("RA [deg]")
    axes[0].set_ylabel("Dec [deg]")
    # axes[0].set_title("Mean contaminated nights")
    cbar1 = fig.colorbar(hb1, ax=axes[0], pad=0.01)
    cbar1.set_label("Average contaminated nights")

    # 2) Mean sunlit fraction
    hb2 = axes[1].hexbin(
        df["ra_plot"],
        df["dec_plot"],
        C=df["sunlit_fraction"],
        reduce_C_function=np.mean,
        gridsize=30,
        cmap="plasma",
        mincnt=1,
        linewidths=0.2,
    )
    axes[1].set_xlim(0, 360)
    axes[1].set_ylim(-65, 25)
    axes[1].set_xlabel("RA [deg]")
    # axes[1].set_ylabel("Dec [deg]")
    # axes[1].set_title("Mean sunlit fraction")
    cbar2 = fig.colorbar(hb2, ax=axes[1], pad=0.01)
    cbar2.set_label("Average sunlit fraction")

    plt.tight_layout()
    plt.savefig(plot_dir / "contaminated_targets_heatmaps.png", dpi=300, bbox_inches="tight")
    plt.show()


def plot_ra_dec_kde_comparison(
        contaminated_targets_df,
        all_targets_df,
        ra_col_all="target_ra",
        dec_col_all="target_dec",
        ra_col_contaminated="ra",
        dec_col_contaminated="dec",
        plot_dir=None
    ):
        """Plot Seaborn KDE density maps for all observed and contaminated targets."""
        if plot_dir is None:
            raise ValueError("Pass plot_dir explicitly")
        plot_dir = Path(plot_dir)
        plot_dir.mkdir(parents=True, exist_ok=True)
        all_df = all_targets_df.copy()
        contam_df = contaminated_targets_df.copy()

        all_ra = pd.to_numeric(all_df[ra_col_all], errors="coerce")
        all_dec = pd.to_numeric(all_df[dec_col_all], errors="coerce")
        contam_ra = pd.to_numeric(contam_df[ra_col_contaminated], errors="coerce")
        contam_dec = pd.to_numeric(contam_df[dec_col_contaminated], errors="coerce")

        all_valid = all_ra.notna() & all_dec.notna()
        contam_valid = contam_ra.notna() & contam_dec.notna()
        contam_sunlit = contam_df.get("n_nights_sunlit_contaminated", pd.Series(0, index=contam_df.index)).fillna(0) > 0
        contam_shadowed = contam_df["n_shadowed_contaminated_visits"] > 0

        all_plot = pd.DataFrame({
            "ra": all_ra[all_valid],
            "dec": all_dec[all_valid],
        }).drop_duplicates()

        contam_sunlit_plot = pd.DataFrame({
            "ra": contam_ra[contam_valid & contam_sunlit],
            "dec": contam_dec[contam_valid & contam_sunlit],
        }).drop_duplicates()

        contam_shadowed_plot = pd.DataFrame({
            "ra": contam_ra[contam_valid & contam_shadowed],
            "dec": contam_dec[contam_valid & contam_shadowed],
        }).drop_duplicates()

        def supports_kde(d):
            a=d[["ra","dec"]].dropna().to_numpy(dtype=float)
            return len(a)>=3 and np.linalg.matrix_rank(a-a.mean(axis=0))==2

        if not supports_kde(all_plot):
            print("Insufficient non-collinear observed positions for KDE.")
            return

        dec_min = max(-90.0, float(all_plot["dec"].min()-2))
        dec_max = min(90.0, float(all_plot["dec"].max()+2))

        # sns.set_theme(style="white", context="notebook")

        fig, axes = plt.subplots(1, 1, figsize=(5, 3), sharex=True, sharey=True)
        cmap_obj = plt.colormaps['Purples'].resampled(256)
        cmap_cols = cmap_obj(np.linspace(0.2, 1.0,256 ))  # Dark purple under color
        my_cmap = LinearSegmentedColormap.from_list("mycmap", cmap_cols)
        # All observed targets: Seaborn KDE density map.
        sns.kdeplot(
            data=all_plot,
            x="ra",
            y="dec",
            fill=True,
            levels=15,
            thresh=0.01,
            cmap=my_cmap,
            alpha=1,
            ax=axes,
            zorder = 0
        )
        # axes[0].scatter(
        #     all_plot["ra"],
        #     all_plot["dec"],
        #     s=2,
        #     c="0.25",
        #     alpha=0.10,
        #     linewidths=0,
        #     zorder=2,
        # )
        # axes[0].set_title("All observed targets")
        cmap_obj = plt.colormaps['Reds'].resampled(256)
        cmap_cols = cmap_obj(np.linspace(0.2, 1.0,256 ))  # Dark purple under color
        my_cmap_r = LinearSegmentedColormap.from_list("mycmap", cmap_cols)
        # Contaminated targets: same KDE style, shown in the foreground.
        if supports_kde(contam_shadowed_plot):
            sns.kdeplot(
                data=contam_shadowed_plot,
                x="ra",
                y="dec",
                fill=False,
                levels=10,
                thresh=0.01,
                cmap=my_cmap_r,
                alpha=1,
                linewidths=.8,
                ax=axes,
                zorder = 1
            )
        else:
            print("Insufficient non-collinear points for contam_shadowed_plot KDE.")
        cmap_obj = plt.colormaps['Greens'].resampled(256)
        cmap_cols = cmap_obj(np.linspace(0.2, 1.0,256 ))  # Dark purple under color
        my_cmap_g = LinearSegmentedColormap.from_list("mycmap", cmap_cols)
        if supports_kde(contam_sunlit_plot):
            sns.kdeplot(
                data=contam_sunlit_plot,
                x="ra",
                y="dec",
                fill=False,
                levels=10,
                thresh=0.01,
                cmap=my_cmap_g,
                alpha=1,
                linewidths=.9,
                ax=axes,
                linestyles="--",
                zorder = 2
            )
        else:
            print("Insufficient non-collinear points for contam_sunlit_plot KDE.")
        # axes[1].scatter(
        #     contam_plot["ra"],
        #     contam_plot["dec"],
        #     s=18,
        #     c="black",
        #     alpha=0.65,
        #     edgecolors="white",
        #     linewidths=0.25,
        #     zorder=3,
        # )
        # axes[1].set_title("Contaminated targets")

        # for ax in axes:
        axes.set_xlim(0, 360)
        axes.set_ylim(dec_min, dec_max)
        axes.set_xlabel("RA [deg]")
        # axes.grid(True, alpha=0.18)
        axes.set_xticks(np.arange(0, 361, 60), minor=False)
        axes.set_yticks(np.arange(-80, 30, 30), minor=False)
        axes.set_ylabel("Dec [deg]")
        axes.legend(
            handles=[
                Line2D([0], [0], color=my_cmap(0.8), lw=3, label="All observed"),
                Line2D([0], [0], color=my_cmap_g(0.8), lw=3, label="Sunlit contaminated"),
                Line2D([0], [0], color=my_cmap_r(0.8), lw=3, label="Shadowed contaminated"),
            ],
            loc="upper right",
            frameon=False,
        )
        plt.tight_layout()
        plt.savefig(
            plot_dir / "ra_dec_seaborn_kde_all_vs_contaminated.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.show()


def plot_contamination_diagnostics(df, plot_dir, contamination_threshold_arcsec=67.5):
    if plot_dir is None:
        raise ValueError("Pass plot_dir explicitly")
    plot_dir = Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)
    if df.empty:
        print("No contamination events to plot.")
        return

    if "contaminated_separation_arcsec" in df.columns:
        vals = df["contaminated_separation_arcsec"].dropna()
        if len(vals):
            plt.figure(figsize=(7, 4))
            plt.hist(vals, bins=30)
            plt.axvline(
                contamination_threshold_arcsec,
                linestyle="--",
                label=f"threshold = {contamination_threshold_arcsec:g} arcsec",
            )
            plt.xlabel("Minimum target-trail separation [arcsec]")
            plt.ylabel("Contamination events")
            plt.legend()
            plt.tight_layout()
            plt.savefig(plot_dir / "contamination_separation_histogram.png", dpi=300, bbox_inches="tight")

    if "t_closest" in df.columns:
        vals = df["t_closest"].dropna()
        if len(vals):
            plt.figure(figsize=(7, 4))
            plt.hist(vals, bins=np.linspace(0, 1, 31))
            plt.xlabel("Closest-approach segment fraction")
            plt.ylabel("Contamination events")
            plt.tight_layout()
            plt.savefig(plot_dir / "contamination_closest_approach_histogram.png", dpi=300, bbox_inches="tight")

    if "sunlit" in df.columns:
        counts = df["illumination"].value_counts().reindex(["sunlit","shadowed","unknown"],fill_value=0)
        labels = counts.index
        plt.figure(figsize=(6, 4))
        plt.bar(labels, counts.values)
        plt.ylabel("Contamination events")
        plt.tight_layout()
        plt.savefig(plot_dir / "contamination_sunlit_counts.png", dpi=300, bbox_inches="tight")

    if "ab_magnitude" in df.columns:
        vals = pd.to_numeric(df["ab_magnitude"][df["sunlit"]==True], errors="coerce").dropna()
        if len(vals):
            plt.figure(figsize=(5, 3))
            plt.hist(vals, bins=30, color="#1F5010")
            plt.xlabel("Satellite AB magnitude at contamination")
            plt.ylabel("Events with brightness")
            plt.gca().invert_xaxis()
            plt.tight_layout()
            plt.savefig(plot_dir / "contamination_ab_magnitude_histogram.png", dpi=300, bbox_inches="tight")


def plot_satellite_median_tle_hist2d(
    summary_df,
    figsize=(7, 5),
    bins=(15, 15),
    plot_dir=None,
    population_label="Satellite",
):
    """Plot a 2D count histogram of per-satellite median TLE values."""
    required = {
        "inclination_median_deg",
        "orbital_altitude_median_km",
    }
    missing = sorted(required - set(summary_df.columns))
    if missing:
        raise KeyError(f"TLE summary is missing required columns: {missing}")

    plot_df = summary_df.copy()
    for column in required:
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce")
    plot_df = plot_df.replace([np.inf, -np.inf], np.nan).dropna(
        subset=list(required)
    )

    if plot_df.empty:
        print("No finite median TLE values available for the 2D histogram.")
        return None

    fig, ax = plt.subplots(figsize=figsize)
    counts, _, _, image = ax.hist2d(
        plot_df["inclination_median_deg"],
        plot_df["orbital_altitude_median_km"],
        bins=bins,
        cmap="viridis",
        cmin=0,
    )
    colorbar = fig.colorbar(image, ax=ax, orientation="horizontal", pad=0.0, location="top")
    colorbar.set_label("Number of satellites")

    label = str(population_label).strip() or "Satellite"
    ax.set_xlabel("Inclination [deg]")
    ax.set_ylabel("Orbital altitude [km]")
    # ax.set_title(f"{label} median TLE distribution")
    ax.grid(True, alpha=0.2)
    fig.tight_layout()

    if plot_dir is not None:
        plot_dir = Path(plot_dir)
        plot_dir.mkdir(parents=True, exist_ok=True)
        safe_label = "_".join(label.lower().split())
        output_path = plot_dir / f"{safe_label}_satellite_median_tle_hist2d.png"
        fig.savefig(output_path, dpi=300, bbox_inches="tight")
        print(f"Saved: {output_path}")

    return ax


def plot_sunlit_satellite_median_tle_kde(summary_df, atmomofcont_df, figsize=(7, 5), plot_dir=None):
    """Plot the distribution of median TLE inclination and orbital altitude."""
    if plot_dir is None:
        raise ValueError("Pass plot_dir explicitly")
    plot_dir = Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)
    required = {
        "satellite_name",
        "inclination_median_deg",
        "orbital_altitude_median_km",
    }
    missing = sorted(required - set(summary_df.columns))
    if missing:
        raise KeyError(f"sunlit_satellite_tle_history_summary is missing: {missing}")

    plot_df = summary_df.copy()
    plot_df["inclination_median_deg"] = pd.to_numeric(
        plot_df["inclination_median_deg"], errors="coerce"
    )
    plot_df["orbital_altitude_median_km"] = pd.to_numeric(
        plot_df["orbital_altitude_median_km"], errors="coerce"
    )
    plot_df = plot_df.dropna(
        subset=["inclination_median_deg", "orbital_altitude_median_km"]
    ).copy()
    plot_df["inclination_mean_deg"] = pd.to_numeric(
        plot_df["inclination_mean_deg"], errors="coerce"
    )
    plot_df["orbital_altitude_mean_km"] = pd.to_numeric(
        plot_df["orbital_altitude_mean_km"], errors="coerce"
    )
    plot_df = plot_df.dropna(
        subset=["inclination_mean_deg", "orbital_altitude_mean_km"]
    ).copy()
    cont_plot_df = atmomofcont_df.copy()

    cont_plot_df["inclination_deg"] = pd.to_numeric(
        cont_plot_df["inclination_deg"], errors='coerce'
    )
    cont_plot_df["orbital_altitude_km"] = pd.to_numeric(
        cont_plot_df["orbital_altitude_km"], errors='coerce'
    )
    cont_plot_df = cont_plot_df.dropna(
        subset=["inclination_deg", "orbital_altitude_km"]
    ).copy()

    if plot_df.empty:
        print("No median TLE orbital parameters are available for plotting.")
        return None

    fig, ax = plt.subplots(figsize=figsize)

    if len(plot_df) >= 2:
        sns.kdeplot(
            data=plot_df,
            x="inclination_median_deg",
            y="orbital_altitude_median_km",
            fill=False,
            levels=9,
            thresh=0.03,
            cmap=my_cmap_b,
            alpha=1,
            ax=ax,
            zorder=2,
            linewidths=1,
            label="Median"
        )
        sns.kdeplot(
            data=plot_df,
            x="inclination_mean_deg",
            y="orbital_altitude_mean_km",
            fill=False,
            levels=9,
            thresh=0.03,
            cmap=my_cmap_r,
            alpha=1,
            ax=ax,
            zorder=3,
            linewidths=1,
            linestyles="--",
            label="Mean"
        )
    # sc = ax.scatter(
    #     plot_df["inclination_median_deg"],
    #     plot_df["orbital_altitude_median_km"],
    #     s=45,
    #     c="#F27C4E",
    #     edgecolors="black",
    #     linewidths=0.6,
    #     alpha=0.9,
    #     zorder=3,
    #     label="Sunlit-contaminating satellites",
    # )
        sns.kdeplot(
            data=cont_plot_df,
            x="inclination_deg",
            y="orbital_altitude_km",
            fill=True,
            levels=9,
            thresh=0.03,
            cmap=my_cmap_g,
            alpha=1,
            ax=ax,
            zorder=1,
            label="At contamination"
        )
    # sc = ax.scatter(
    #     plot_df["inclination_median_deg"],
    #     plot_df["orbital_altitude_median_km"],
    #     s=45,
    #     c="#F27C4E",
    #     edgecolors="black",
    #     linewidths=0.6,
    #     alpha=0.9,
    #     zorder=3,
    #     label="Sunlit-contaminating satellites",
    # )

    ax.set_xlabel("Inclination [deg]")
    ax.set_ylabel("Orbital altitude [km]")
    ax.set_ylim(300, 610)
    ax.set_xlim(30, 110)
    # ax.grid(True, alpha=0.18)
    legend_handles = [
        Line2D([0], [0], color=my_cmap_g(0.8), lw=3, label="Snapshot used in simulation"),
        Line2D([0], [0], color=my_cmap_b(0.8), lw=2, label="Median TLE values"),
        Line2D([0], [0], color=my_cmap_r(0.8), lw=2, linestyle="--", label="Mean TLE values"),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="lower right", fontsize=11)
    plt.tight_layout()

    plot_dir.mkdir(parents=True, exist_ok=True)
    output_path = plot_dir / "sunlit_satellite_median_tle_altitude_inclination_kde.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.show()

    print(f"Saved: {output_path}")
    return ax


def plot_sunlit_satellite_minmax_tle_kde(summary_df, atmomofcont_df, figsize=(7, 5), plot_dir=None):
        """Plot the distribution of median TLE inclination and orbital altitude."""
        if plot_dir is None:
            raise ValueError("Pass plot_dir explicitly")
        plot_dir = Path(plot_dir)
        plot_dir.mkdir(parents=True, exist_ok=True)
        required = {
            "satellite_name",
            "inclination_median_deg",
            "orbital_altitude_median_km",
        }
        missing = sorted(required - set(summary_df.columns))
        if missing:
            raise KeyError(f"sunlit_satellite_tle_history_summary is missing: {missing}")

        plot_df = summary_df.copy()
        plot_df["inclination_min_deg"] = pd.to_numeric(
            plot_df["inclination_min_deg"], errors="coerce"
        )
        plot_df["orbital_altitude_min_km"] = pd.to_numeric(
            plot_df["orbital_altitude_min_km"], errors="coerce"
        )
        plot_df = plot_df.dropna(
            subset=["inclination_min_deg", "orbital_altitude_min_km"]
        ).copy()

        plot_df["inclination_max_deg"] = pd.to_numeric(
            plot_df["inclination_max_deg"], errors="coerce"
        )
        plot_df["orbital_altitude_max_km"] = pd.to_numeric(
            plot_df["orbital_altitude_max_km"], errors="coerce"
        )
        plot_df = plot_df.dropna(
            subset=["inclination_max_deg", "orbital_altitude_max_km"]
        ).copy()

        cont_plot_df = atmomofcont_df.copy()

        cont_plot_df["inclination_deg"] = pd.to_numeric(
            cont_plot_df["inclination_deg"], errors='coerce'
        )
        cont_plot_df["orbital_altitude_km"] = pd.to_numeric(
            cont_plot_df["orbital_altitude_km"], errors='coerce'
        )
        cont_plot_df = cont_plot_df.dropna(
            subset=["inclination_deg", "orbital_altitude_km"]
        ).copy()
        if plot_df.empty:
            print("No median TLE orbital parameters are available for plotting.")
            return None

        fig, ax = plt.subplots(figsize=figsize)

        if len(plot_df) >= 2:
            sns.kdeplot(
                data=plot_df,
                x="inclination_min_deg",
                y="orbital_altitude_min_km",
                fill=False,
                levels=12,
                thresh=0.03,
                cmap=my_cmap_b,
                alpha=1,
                ax=ax,
                zorder=2,
                linewidths=1,
                label="Min"
            )
            sns.kdeplot(
                data=plot_df,
                x="inclination_max_deg",
                y="orbital_altitude_max_km",
                fill=False,
                levels=12,
                thresh=0.03,
                cmap=my_cmap_r,
                alpha=1,
                ax=ax,
                zorder=3,
                linewidths=1,
                linestyles="--",
                label="Max"
            )
        # sc = ax.scatter(
        #     plot_df["inclination_median_deg"],
        #     plot_df["orbital_altitude_median_km"],
        #     s=45,
        #     c="#F27C4E",
        #     edgecolors="black",
        #     linewidths=0.6,
        #     alpha=0.9,
        #     zorder=3,
        #     label="Sunlit-contaminating satellites",
        # )
            sns.kdeplot(
                data=cont_plot_df,
                x="inclination_deg",
                y="orbital_altitude_km",
                fill=True,
                levels=12,
                thresh=0.03,
                cmap=my_cmap_g,
                alpha=1,
                ax=ax,
                zorder=1,
                label="At contamination"
            )
        ax.set_xlabel("Inclination [deg]")
        ax.set_ylabel("Orbital altitude [km]")
        ax.set_ylim(100, 650)
        ax.set_xlim(30, 110)
        # ax.grid(True, alpha=0.18)
        legend_handles = [
            Line2D([0], [0], color=my_cmap_g(0.8), lw=3, label="Snapshot used in simulation"),
            Line2D([0], [0], color=my_cmap_b(0.8), lw=2, label="Min TLE values"),
            Line2D([0], [0], color=my_cmap_r(0.8), lw=2, linestyle="--", label="Max TLE values"),
        ]
        ax.legend(handles=legend_handles, frameon=False, loc="lower right", fontsize=11)

        plt.tight_layout()

        plot_dir.mkdir(parents=True, exist_ok=True)
        output_path = plot_dir / "sunlit_satellite_minmax_tle_altitude_inclination_kde.png"
        plt.savefig(output_path, dpi=300, bbox_inches="tight")
        plt.show()

        print(f"Saved: {output_path}")
        return ax


def plot_contaminated_targets_mollweide(contaminated_targets_df, ax=None, figsize=(10, 6), plot_dir=None):
    """
    Plot contaminated targets on the sky in RA/Dec.
    Marker shape encodes n_contaminated_visits:
    1 -> circle
    2 -> triangle
    3 -> square
    Marker color encodes the ratio:
    n_nights_sunlit_contaminated / n_nights_total
    with a continuous colormap and colorbar.
    """
    df = contaminated_targets_df.copy()
    required = {"target_name", "ra", "dec", "n_contaminated_visits", "n_nights_total", "n_nights_sunlit_contaminated"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise KeyError(f"Missing required columns: {missing}")

    df = df.dropna(subset=["ra", "dec"]).copy()

    # Guard against zero total nights.
    df["sunlit_fraction"] = (
        pd.to_numeric(df["n_nights_sunlit_contaminated"], errors="coerce")
        / pd.to_numeric(df["n_nights_total"], errors="coerce").replace(0, np.nan)
    )
    df["sunlit_fraction"] = df["sunlit_fraction"].clip(lower=0, upper=1)

    marker_map = {
        1: "o",
        2: "^",
        3: "s",
    }

    size_map = {
        1: 50/2,
        2: 80/2,
        3: 110/2,
    }


    # RA in [0, 360) -> longitude in [-180, 180) for Mollweide
    lon = np.radians(df["ra"] - 180.0)
    lat = np.radians(df["dec"])

    fig = plt.figure(figsize=figsize)
    ax = fig.add_subplot(111, projection="mollweide")

    # Optional: add a tiny jitter in display only
    rng = np.random.default_rng(0)
    lon += rng.normal(0, 0.01, len(df))
    lat += rng.normal(0, 0.01, len(df))

    sizes = df["n_contaminated_visits"].map({1: 40, 2: 70, 3: 100}).fillna(60)
    markers = df["n_contaminated_visits"].map({1: "o", 2: "^", 3: "s"}).fillna("D")

    for n in sorted(df.n_contaminated_visits.unique()):
        sub = df[df["n_contaminated_visits"] == n]
        if sub.empty:
            continue
        l = np.radians(sub["ra"] - 180.0)
        b = np.radians(sub["dec"])
        ax.scatter(
            l, b,
            s={1: 40, 2: 70, 3: 100}.get(int(n), 60),
            marker={1: "o", 2: "^", 3: "s"}.get(int(n), "D"),
            c=sub["sunlit_fraction"],
            cmap="viridis",
            vmin=0,
            vmax=1,
            alpha=0.8,
            edgecolor="black",
            linewidth=0.4,
        )

    ax.set_title("Contaminated targets")
    ax.grid(True, alpha=0.3)
    cbar = fig.colorbar(ax.collections[0], ax=ax, pad=0.04)
    cbar.set_label("Sunlit contaminated nights / total nights")
    if plot_dir is not None:
        plot_dir = Path(plot_dir)
        plot_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(plot_dir/"contaminated_targets_mollweide.png",dpi=300)
    return ax

import matplotlib.pyplot as plt


def plot_satellite_median_tle_scatter(
    sunlit_summary_df,
    shadowed_summary_df,
    non_contaminating_summary_df,
    figsize=(8, 6),
    plot_dir=None,
    xlim=None,
    ylim=None,
    bbox=(0,1)
):
    """
    Compare median orbital inclination and altitude distributions
    of contaminating and non-contaminating satellites.
    """

    xcol = "inclination_median_deg"
    ycol = "orbital_altitude_median_km"

    def prepare_data(df):
        df = df.reindex(columns=["satellite_name", xcol, ycol]).copy()

        df[xcol] = pd.to_numeric(df[xcol], errors="coerce")
        df[ycol] = pd.to_numeric(df[ycol], errors="coerce")

        return df.loc[
            np.isfinite(df[xcol]) & np.isfinite(df[ycol])
        ]

    sunlit = prepare_data(sunlit_summary_df)
    shadowed = prepare_data(shadowed_summary_df)
    non_contaminating = prepare_data(non_contaminating_summary_df)

    fig, ax = plt.subplots(figsize=figsize)

    # Background population
    ax.scatter(
        non_contaminating[xcol],
        non_contaminating[ycol],
        color="gray",
        s=100,
        alpha=0.20,
        linewidths=0,
        rasterized=True,
        label=f"Non-contaminating (N={len(non_contaminating)})",
        zorder=1,
    )

    # Sunlit contaminating satellites
    ax.scatter(
        sunlit[xcol],
        sunlit[ycol],
        facecolors="none",
        edgecolors="purple",
        s=50,
        linewidths=1.5,
        alpha=0.8,
        label=f"Sunlit (N={len(sunlit)})",
        zorder=2,
    )

    # Shadowed contaminating satellites
    ax.scatter(
        shadowed[xcol],
        shadowed[ycol],
        facecolors="orange",
        edgecolors="none",
        s=20,
        linewidths=1.2,
        alpha=0.3,
        label=f"Shadowed (N={len(shadowed)})",
        zorder=3,
    )

    ax.set_xlabel("Inclination [deg]")
    ax.set_ylabel("Orbital altitude [km]")

    if xlim is not None:
        ax.set_xlim(xlim)

    if ylim is not None:
        ax.set_ylim(ylim)

    ax.grid(alpha=0.15)
    ax.legend(bbox_to_anchor=bbox  ,loc="lower left", markerscale=1.5)

    fig.tight_layout()

    if plot_dir is not None:
        plot_dir.mkdir(parents=True, exist_ok=True)

        fig.savefig(
            plot_dir / "satellite_median_tle_scatter.png",
            dpi=300,
            bbox_inches="tight",
        )

    return fig, ax