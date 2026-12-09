"""idsurf: inverse design of shape-morphing surfaces.

Three core tools, built in this order:

1. ``idsurf.flatten``  : target surface -> flat layout, director and stretch per face
                         (geometric ARAP / conformal flattening, then actuation-aware local-global).
2. ``idsurf.forward``  : Saint-Venant-Kirchhoff / Koiter shell simulation of a programmed sheet (planned).
3. ``idsurf.adjoint``  : adjoint optimisation of director, stretch and natural curvature (planned).

The material enters only through an actuation model (``idsurf.actuation``): LCE sheets and pneumatic
channel plates share all the rest.
"""
__version__ = "0.1.0.dev0"
