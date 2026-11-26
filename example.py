"""Worked example: steel beam, simply supported, point load + UDL.

Run:  python example.py
Saves the diagrams to example.png.
"""

from beam import Beam

# Rectangular steel section, 50 mm wide x 100 mm deep
b, h = 0.050, 0.100            # m
I = b * h**3 / 12              # second moment of area, m^4
E = 200e9                      # Young's modulus of steel, Pa

beam = Beam(length=4.0, E=E, I=I, support="simply_supported")
beam.add_point_load(P=10e3, x=1.5)   # 10 kN at 1.5 m
beam.add_udl(w=2e3)                  # 2 kN/m over the whole span

s = beam.summary()
print("Reactions:")
for name, value in s["reactions"].items():
    print(f"  {name} = {value / 1e3:.3f} kN")
V, xV = s["max_shear"]
M, xM = s["max_moment"]
y, xy = s["max_deflection"]
print(f"Max shear force    = {V / 1e3:8.3f} kN    at x = {xV:.3f} m")
print(f"Max bending moment = {M / 1e3:8.3f} kN·m  at x = {xM:.3f} m")
print(f"Max deflection     = {y * 1e3:8.3f} mm    at x = {xy:.3f} m")

# Max bending stress: sigma = M * c / I, with c = h / 2
sigma = abs(M) * (h / 2) / I
print(f"Max bending stress = {sigma / 1e6:8.1f} MPa")

beam.plot("example.png", title="4 m steel beam: 10 kN point load + 2 kN/m UDL")
print("Saved example.png")
