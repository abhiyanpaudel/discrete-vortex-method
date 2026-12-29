# Discrete Vortex Method

Discrete vortex method using lumped vortices on NACA 4-digit airfoils. For the mathematical formulation, see Katz and Plotkin, *Low-Speed Aerodynamics*, p. 263.

| Method | MATLAB | Python |
|---|---|---|
| Camber line | [dvm_camberline.m](dvm_camberline.m) | [camberline](python/discrete_vortex_method/dvm.py) |
| Airfoil surface | [dvm_airfoil_surface.m](dvm_airfoil_surface.m) | — |
| Ground effect | [dvm_ground_effect.m](dvm_ground_effect.m) | [ground_effect](python/discrete_vortex_method/ground.py) |
| Ground effect with prescribed free-air lift | [dvm_based_model.m](dvm_based_model.m) | [ground_effect with cl_ref](python/discrete_vortex_method/ground.py) |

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

## Ground effect

```python
from discrete_vortex_method import ground_effect

r = ground_effect("2212", alpha_deg=3, h_qcp=0.25, panels=100)
print(r.cl, r.cl_free)
```

Measure `h_qcp` from the wall to the quarter point of the straight chord, in the same units as `c`. Python rotates both coordinates from the original camber line. Each image has opposite circulation. The lift calculation includes the velocity induced by the images at the real vortices.

The wall is flat and impermeable. The model excludes waves, viscous effects and finite span. Add `--height 0.25` to plot a case at `h/c = 0.25`.

### Prescribed free-air lift

Use a reference section lift coefficient at the same incidence and flow conditions. The modified DVM fits that lift while minimizing the normal velocity error on the camber line, then transfers the circulation to the ground case. This relaxes tangency on the camber line. The image vortices still enforce zero normal velocity at the wall.

The example uses an illustrative reference of 0.58. Both calls use a unit chord and speed.

```matlab
[cl,cl_free] = dvm_based_model('2212',3,0.25,0.58,100);
```

```python
from discrete_vortex_method import ground_effect

r = ground_effect("2212", 3, 0.25, 100, cl_ref=0.58)
print(r.cl, r.cl_free, r.cl_ref)  # 0.72685, 0.52442, 0.58
```

`cl_free` is the original free-air DVM result. Omit `cl_ref` in Python for the standard solution. The revised MATLAB function uses quarter-chord height and a dimensionless reference in place of the fixed lift in the earlier script.

The lift constraint follows Partha Mondal, *Wing in Ground Effect*, IISc, 2013, §4.2, Eqs. (4.1)–(4.4).

Run `python -m unittest discover -s python/tests` for the [tests](python/tests).

## Use and attribution

These examples are intended for education and numerical experimentation. The software is available under the [MIT License](LICENSE). Third-party material retains its original terms.
