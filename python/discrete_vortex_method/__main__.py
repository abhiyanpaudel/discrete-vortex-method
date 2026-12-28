import argparse

from .dvm import _naca, camberline
from .ground import _outline, ground_effect


def plot(series, result, alpha, height):
    import matplotlib.pyplot as plt
    import numpy as np

    fig, (foil, load) = plt.subplots(2, 1, sharex=True, layout="constrained")
    if height is None:
        x, yc, dx, dy = _naca(series, 200, 1.)
        foil.plot(x - dx, yc + dy, "k", x + dx, yc - dy, "k")
    else:
        upper, lower = _outline(series, np.deg2rad(alpha), 1., height)
        foil.plot(*upper, "k", *lower, "k")
        foil.axhline(0., color="0.4", lw=1)
        foil.plot(result.x_vort, -result.y_vort, "o", ms=3, fillstyle="none", label="Image")
    foil.plot(result.x_panel, result.y_panel, "k--", lw=0.8)
    foil.plot(result.x_vort, result.y_vort, "o", ms=4, label="Vortex")
    foil.plot(result.x_coll, result.y_coll, "d", ms=4, label="Control point")
    foil.set_aspect("equal")
    foil.set_ylabel("y/c")
    foil.legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncols=2)
    load.stem(result.x_vort, result.panel_cl, basefmt="k-")
    load.set_xlabel("x/c")
    load.set_ylabel(r"$\Delta c_l$")
    fig.suptitle(f"NACA {series}     $c_l$ = {result.cl:.5f}")
    plt.show()


def main():
    parser = argparse.ArgumentParser(description="NACA camber-line discrete vortex method")
    parser.add_argument("series", nargs="?", default="2212")
    parser.add_argument("--alpha", type=float, default=3., help="angle of attack in degrees")
    parser.add_argument("--panels", type=int, default=100)
    parser.add_argument("--placement", choices=["camber", "matlab"], default="camber")
    parser.add_argument("--height", type=float, help="quarter-chord height divided by chord")
    parser.add_argument("--cl-ref", type=float, help="reference free-air lift coefficient for --height")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    try:
        if args.height is None:
            if args.cl_ref is not None:
                parser.error("--cl-ref requires --height")
            result = camberline(args.series, args.alpha, args.panels, placement=args.placement)
        else:
            if args.placement != "camber":
                parser.error("--height uses camber-line coordinates")
            result = ground_effect(args.series, args.alpha, args.height, args.panels, cl_ref=args.cl_ref)
    except ValueError as error:
        parser.error(str(error))
    print(f"NACA {args.series}   alpha = {args.alpha:g} deg   panels = {args.panels}   cl = {result.cl:.8f}")
    if args.height is not None:
        print(f"h/c = {args.height:g}   free-air DVM cl = {result.cl_free:.8f}")
        if result.cl_ref is not None:
            print(f"reference free-air cl = {result.cl_ref:.8f}")
    if args.plot:
        plot(args.series, result, args.alpha, args.height)


if __name__ == "__main__":
    main()
