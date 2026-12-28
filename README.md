# Neutron Slowing Down by Elastic Scattering (Monte Carlo)

Monte Carlo simulation of fission neutrons (2 MeV) slowing down to thermal energy (0.025 eV) through elastic collisions in H-1, H-2, Be-9 and C-12. The mean increase in lethargy per collision (xi) and the number of collisions to thermalize are benchmarked against the analytical slowing-down theory.

![Slowing down](slowing_down.png)

| Moderator | xi (analytical) | xi (MC) | Collisions (analytical) | Collisions (MC) |
|---|---|---|---|---|
| H-1 | 1.0000 | 1.0001 | 18.2 | 19.2 |
| H-2 | 0.7253 | 0.7262 | 25.1 | 25.9 |
| Be-9 | 0.2066 | 0.2066 | 88.1 | 88.8 |
| C-12 | 0.1578 | 0.1578 | 115.3 | 116.0 |

The MC collision count is about one higher than ln(E0/E_th)/xi because the last collision overshoots the thermal threshold. Carbon needs about six times more collisions than hydrogen, which is why water is a much more compact moderator than graphite.

Assumptions: elastic scattering only, isotropic in the center-of-mass frame, target nuclei at rest, no absorption.

Run with `python neutron_slowing_down.py` (requires numpy and matplotlib).
