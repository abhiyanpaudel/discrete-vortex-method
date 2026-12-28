# Discrete Vortex Method

Discrete vortex method using lumped vortices on NACA 4-digit airfoils. For the mathematical formulation, see Katz and Plotkin, *Low-Speed Aerodynamics*, p. 263.

| Method | MATLAB | Python |
|---|---|---|
| Camber line | [dvm_camberline.m](dvm_camberline.m) | [camberline](python/discrete_vortex_method/dvm.py) |
| Airfoil surface | [dvm_airfoil_surface.m](dvm_airfoil_surface.m) | — |
| Ground effect | [dvm_ground_effect.m](dvm_ground_effect.m) | — |

## Python 3.10+

Run `python -m pip install -e .` from the repository root.

```python
from discrete_vortex_method import camberline

airfoil = camberline("2212", alpha_deg=3, panels=100)
print(airfoil.cl)  # 0.52442058
```

The default uses chordwise stations on the mean camber line. To reproduce `dvm_camberline.m`, use `placement="matlab"`. The MATLAB script pairs upper-surface x coordinates with camber heights and uses `n = 100` for 50 camber panels.

`gamma` gives clockwise-positive circulation per panel. `panel_cl` sums to the section lift coefficient. The model assumes steady, incompressible, inviscid flow in two dimensions.

For a plot, install `python -m pip install -e ".[plot]"` and run `python -m discrete_vortex_method 2212 --alpha 3 --panels 100 --plot`.

Run `python -m unittest discover -s python/tests` for the [tests](python/tests/test_dvm.py).
