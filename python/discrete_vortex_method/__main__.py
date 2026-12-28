import argparse

from .dvm import _naca, camberline


def plot(series, result):
    import matplotlib.pyplot as plt

    fig, (foil, load) = plt.subplots(2, 1, sharex=True, layout="constrained")
    x, yc, dx, dy = _naca(series, 200, 1.)
    foil.plot(x - dx, yc + dy, "k", x + dx, yc - dy, "k")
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
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    try:
        result = camberline(args.series, args.alpha, args.panels, placement=args.placement)
    except ValueError as error:
        parser.error(str(error))
    print(f"NACA {args.series}   alpha = {args.alpha:g} deg   panels = {args.panels}   cl = {result.cl:.8f}")
    if args.plot:
        plot(args.series, result)


if __name__ == "__main__":
    main()
