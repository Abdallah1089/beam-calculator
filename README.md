# Beam Calculator

A Python program that analyses a loaded beam. You give it the beam's length, material and
cross-section, and the loads on it, and it calculates:

- the **support reactions**
- the **shear force** and **bending moment** along the beam
- the **deflection** (how much the beam sags)

and plots all three. The bending moment diagram shows where the beam is most heavily loaded,
which is where it is most likely to fail. Working this out by hand takes time for every new
load case; the program does it instantly.

Supports: simply supported (including overhangs) and cantilever.
Loads: point loads and uniformly distributed loads (UDLs).

## How I checked it's right

Before trusting the code, I solved the example beam by hand: a 4 m simply supported steel beam
with a 10 kN point load at 1.5 m and a 2 kN/m UDL along the whole length.

1. Replaced the UDL with one equivalent force: 2 kN/m x 4 m = 8 kN, acting at the middle (2 m).
2. Took moments about support A to find R_B, then used "ups = downs" to find R_A.
3. Cut the beam at 1.5 m (under the point load) and took moments about the cut to find the
   bending moment there.

| Quantity | My hand calc | Program | Error |
|---|---|---|---|
| R_A | 10.25 kN | 10.250 kN | 0 % |
| R_B | 7.75 kN | 7.750 kN | 0 % |
| Max bending moment | 13.125 kN·m | 13.125 kN·m | 0 % |

Deflection is checked by automated tests (`test_beam.py`) against standard textbook formulas,
e.g. PL³/48EI for a central point load and 5wL⁴/384EI for a full-length UDL. All tests pass.

My hand calculations:

| Reactions | Bending moment at the cut |
|---|---|
| ![Hand calc: reactions](hand_calc_1.jpg) | ![Hand calc: bending moment](hand_calc_2.jpg) |

## Example output

![Shear force, bending moment and deflection diagrams](example.png)

```
Reactions:
  R_A = 10.250 kN
  R_B = 7.750 kN
Max shear force    =   10.250 kN    at x = 0.000 m
Max bending moment =   13.125 kN·m  at x = 1.500 m
Max deflection     =  -22.687 mm    at x = 1.906 m
Max bending stress =    157.5 MPa
```

## How it works

1. **Reactions** from equilibrium: moments about one support, then vertical force balance.
2. **Shear force and bending moment** at each point by adding up all the forces (and their
   moments) to the left of that point.
3. **Deflection** by integrating the bending moment twice (EI·y'' = M), with the deflection
   set to zero at the supports.

## How to run

```
pip install -r requirements.txt
python example.py      # prints results and saves example.png
python -m pytest       # runs the validation tests
```

## Next steps

- **Will the beam fail?** Compare the maximum bending stress with the material's yield strength
  and report a factor of safety. (In the example, 157.5 MPa is below the yield strength of
  common structural steel, around 275 MPa.)
- Support beams whose cross-section changes along the length.
- Add applied moments and more support types.
