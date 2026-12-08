"""
Primo sguardo a un run SELDOM H8 2023-08 (ROOT TTree 't').

Uso:  python explore.py ROOT/run720230.ROOT [--det4 C5|C4] [--outdir plots_720230]

Rami: xpos[8] = x1,y1,x2,y2,x3,y3,x4,y4 [mm]; nstrip[8] = larghezza cluster (strip);
      xinfo[5] = ROT, CRAD, LAT LIN, LAT BIG, NONE; info_plus[2] = step gonio, spill; ievent.
ATTENZIONE: nstrip e' la larghezza del cluster, NON il numero di cluster. I file contengono
            gia' solo gli eventi single-cluster (~26% degli eventi acquisiti).
Valori sentinella (4001.9, 3001.9, 2001.9, -1000, -5000, -7000, -8000) = cluster mancante.

Geometria (da logbook, run < 720360), z rispetto al cristallo, in m:
  T1 = -9.64, T2 = -0.43, T3 = +0.48, C4 = +1.08, C5 = +11.18
Dal 720360 il 4o piano e' C4 (piu' vicino) e le distanze cambiano: verificare nel logbook.
"""
import argparse, os
import numpy as np
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Z = {"T1": -9.64, "T2": -0.43, "T3": 0.48, "C4": 1.08, "C5": 11.18}


def load(path):
    a = uproot.open(path)["t"].arrays(library="np")
    x, ns = a["xpos"], a["nstrip"]
    ok = np.all(np.abs(x) < 50, axis=1) & np.all(ns > 0, axis=1)   # toglie i sentinella
    print(f"eventi: {len(x)}  validi: {ok.sum()} ({ok.mean():.3%})  "
          f"ievent max {a['ievent'].max()} -> frazione tenuta {len(x)/a['ievent'].max():.1%}")
    print("goniometro [ROT, CRAD, LAT LIN, LAT BIG, NONE] (primo evento):", a["xinfo"][0])
    return x[ok], a["xinfo"][ok], a["ievent"][ok]


def angles(X, det4):
    z4 = Z[det4]
    out = {}
    for v, off in (("x", 0), ("y", 1)):
        x1, x2, x3, x4 = (X[:, 2 * k + off] for k in range(4))
        th_in = (x2 - x1) / (Z["T2"] - Z["T1"]) * 1e3      # mm/m -> urad (x1e3)
        th_out = (x4 - x3) / (z4 - Z["T3"]) * 1e3
        out[v] = (th_in, th_out, th_out - th_in)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--det4", default="C5", choices=["C4", "C5"])
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()
    outdir = "plots"
    os.makedirs(outdir, exist_ok=True)

    X, xinfo, ievent = load(args.root)
    ang = angles(X, args.det4)

    fig, ax = plt.subplots(2, 3, figsize=(17, 8))
    for r, v in enumerate("xy"):
        th_in, th_out, d = ang[v]
        med = np.median(d)           # offset di allineamento (non fisica)
        dd = d - med
        core = np.abs(dd) < 30
        print(f"[{v}] mediana dTheta = {med:.1f} urad (offset allineamento); "
              f"sigma core ~ {dd[core].std():.2f} urad; frazione |dd|>30 urad = {(~core).mean():.3%}; "
              f"theta_in media/std = {th_in.mean():.1f}/{th_in.std():.1f} urad")
        h, e = np.histogram(dd, bins=np.arange(-200, 200, 5))
        ax[r, 0].step(e[:-1], h, where="post"); ax[r, 0].set_yscale("log")
        ax[r, 0].set_title(f"d_theta_{v} - mediana ({med:.0f} urad)"); ax[r, 0].set_xlabel("urad")
        ax[r, 1].hist2d(th_in, dd, bins=[60, np.arange(-200, 200, 6)], norm=matplotlib.colors.LogNorm())
        ax[r, 1].set_xlabel(f"theta_in,{v} [urad]"); ax[r, 1].set_ylabel("d_theta [urad]")
        ax[r, 2].hist2d(X[:, 2 + r], dd, bins=[60, np.arange(-200, 200, 6)], norm=matplotlib.colors.LogNorm())
        ax[r, 2].set_xlabel(f"{v}2 [mm]"); ax[r, 2].set_ylabel("d_theta [urad]")
    plt.tight_layout()
    run_num = os.path.basename(args.root).split(".")[0]
    plt.savefig(f"plots/first_look_{run_num}.png", dpi=100)


if __name__ == "__main__":
    main()