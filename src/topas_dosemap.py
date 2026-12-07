#!/usr/bin/env python3
"""
topas_dosemap.py

A DoseMap is a 2D array (ny, nx) of dose per decay [Gy] plus an optional
uncertainty. It can be built from:
  * a TOPAS CSV output                    DoseMap.from_topas_csv(...)
  * several independent TOPAS runs        DoseMap.combine([...])
  * a MIRD calculation  D = N (*) S       DoseMap.from_mird(N, S)
and compared with each other:             a.compare(b)

Quick look at a result from the shell:
  python topas_dosemap.py Lu177_homogeneous_dose.csv --nx 11 --ny 14
"""
import argparse
import numpy as np


class DoseMap:
    def __init__(self, mean, std=None, label="", pixel_um=49.5):
        self.mean = np.asarray(mean, dtype=float)      # [Gy per decay]
        self.std = None if std is None else np.asarray(std, dtype=float)
        self.label = label
        self.pixel_um = pixel_um
        self.extra = {}                                # raw extra columns

    # ------------------------------------------------------------- builders
    @classmethod
    def from_topas_csv(cls, path, nx, ny,
                       columns=("sum", "mean", "std", "histories"),
                       label=None, pixel_um=49.5):
        """Read a TOPAS CSV. Columns after the 3 bin indices must follow the
        order of the scorer's Report list (default: Sum, Mean,
        Standard_Deviation, Histories, as in the parameter files)."""
        data = np.loadtxt(path, delimiter=",", comments="#", ndmin=2)
        ix = data[:, 0].astype(int)
        iy = data[:, 1].astype(int)
        iz = data[:, 2].astype(int)
        ix -= ix.min()
        iy -= iy.min()
        if iz.max() != iz.min():
            raise ValueError("More than one Z bin: expected the 1-slice scorer.")
        if ix.max() + 1 != nx or iy.max() + 1 != ny:
            raise ValueError(f"CSV grid is {ix.max()+1}x{iy.max()+1}, "
                             f"expected {nx}x{ny}.")
        fields = {}
        for c, name in enumerate(columns):
            arr = np.full((ny, nx), np.nan)
            arr[iy, ix] = data[:, 3 + c]               # placed by index, not by row order
            fields[name] = arr
        m = cls(fields["mean"], fields.get("std"),
                label=label or str(path), pixel_um=pixel_um)
        m.extra = {k: v for k, v in fields.items() if k not in ("mean", "std")}
        return m

    @classmethod
    def combine(cls, maps, label="combined runs"):
        """Average independent runs (different seeds). The uncertainty is the
        standard error of the mean across runs, which needs no assumption
        about what TOPAS' Standard_Deviation means."""
        stack = np.stack([m.mean for m in maps])
        n = len(maps)
        std = stack.std(axis=0, ddof=1) / np.sqrt(n) if n > 1 else None
        return cls(stack.mean(axis=0), std, label=label,
                   pixel_um=maps[0].pixel_um)

    @classmethod
    def from_mird(cls, N, S, label="MIRD", pixel_um=49.5):
        """D(target) = sum_source N(source) * S(target <- source).

        N : (ny, nx) decays per source voxel.
        S : (2*ny-1, 2*nx-1) kernel [Gy/decay] indexed by voxel offset, with
            zero offset at the centre element. For several source slices,
            sum the slice kernels first (S_total = S_slice1 + S_slice2 + ...,
            each already weighted by the number of decays in that slice).
        """
        from scipy.signal import convolve2d
        N = np.asarray(N, dtype=float)
        S = np.asarray(S, dtype=float)
        ny, nx = N.shape
        if S.shape != (2 * ny - 1, 2 * nx - 1):
            raise ValueError(f"S must be {(2*ny-1, 2*nx-1)}, got {S.shape}")
        D = convolve2d(N, S, mode="same")
        return cls(D / N.sum(), None, label=label, pixel_um=pixel_um)  # per average decay

    # ------------------------------------------------------------- analysis
    @property
    def shape(self):
        return self.mean.shape

    def rel_unc(self):
        """Relative uncertainty map (needs std)."""
        if self.std is None:
            raise ValueError("No uncertainty stored.")
        return self.std / self.mean

    def profile(self, row=None, col=None):
        """Dose along one row (x profile) or one column (y profile)."""
        if (row is None) == (col is None):
            raise ValueError("Give exactly one of row= or col=.")
        if row is not None:
            return self.mean[row, :], None if self.std is None else self.std[row, :]
        return self.mean[:, col], None if self.std is None else self.std[:, col]

    def compare(self, other):
        """Voxel-wise comparison self vs other (e.g. MC vs MIRD).
        Returns dict(ratio, diff, z). z needs uncertainties on both maps."""
        out = {"ratio": self.mean / other.mean,
               "diff": self.mean - other.mean}
        if self.std is not None and other.std is not None:
            out["z"] = out["diff"] / np.hypot(self.std, other.std)
        elif self.std is not None:
            out["z"] = out["diff"] / self.std
        return out

    # -------------------------------------------------------------- plotting
    def plot(self, ax=None, scale=1.0, unit="Gy/decay", cmap="viridis",
             rois=None, title=None, colorbar=True):
        """Show the map. Row 0 on top, as in the autoradiography figure.
        rois = {'ROI1': ('row', 1), 'ROI3': ('col', 2)} draws red outlines."""
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
        if ax is None:
            _, ax = plt.subplots(figsize=(5, 6))
        ny, nx = self.shape
        im = ax.imshow(self.mean * scale, cmap=cmap, origin="upper")
        if colorbar:
            ax.figure.colorbar(im, ax=ax, label=unit)
        for name, (kind, k) in (rois or {}).items():
            if kind == "row":
                ax.add_patch(Rectangle((-.5, k - .5), nx, 1, fill=False, ec="red", lw=2))
            else:
                ax.add_patch(Rectangle((k - .5, -.5), 1, ny, fill=False, ec="red", lw=2))
            ax.text(-.4 if kind == "row" else k, k if kind == "row" else -.8,
                    name, color="red", fontsize=8, ha="left", va="center")
        ax.set_xlabel("x voxel")
        ax.set_ylabel("y voxel")
        ax.set_title(title or self.label)
        return ax

    def plot_compare(self, other, scale=1.0, unit="Gy/decay"):
        """Three panels: self, other, and ratio/z-score."""
        import matplotlib.pyplot as plt
        c = self.compare(other)
        fig, axs = plt.subplots(1, 3, figsize=(14, 5))
        self.plot(axs[0], scale, unit)
        other.plot(axs[1], scale, unit)
        key, lab = ("z", "z-score") if "z" in c else ("ratio", "ratio")
        im = axs[2].imshow(c[key], cmap="coolwarm", origin="upper",
                           vmin=(-4 if key == "z" else 0.9),
                           vmax=(4 if key == "z" else 1.1))
        fig.colorbar(im, ax=axs[2], label=f"{self.label} vs {other.label}: {lab}")
        axs[2].set_title(lab)
        fig.tight_layout()
        return fig


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--nx", type=int, default=11)
    ap.add_argument("--ny", type=int, default=14)
    ap.add_argument("--scale", type=float, default=1.0,
                    help="multiply dose before plotting (e.g. 1e12 for pGy)")
    ap.add_argument("--unit", default="Gy/decay")
    a = ap.parse_args()
    for f in a.csv:
        m = DoseMap.from_topas_csv(f, a.nx, a.ny)
        print(f, "mean dose over map:", np.nanmean(m.mean), "Gy/decay")
        m.plot(scale=a.scale, unit=a.unit)
    plt.show()
