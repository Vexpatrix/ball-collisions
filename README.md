# Hard-ball collisions beyond a single packing

Daniel Duncan

The [manuscript](ball-collisions.tex) gives a sharp bound for four balls at a single packing and lower bounds for freely moving balls. The [verifier](anc/verify.py) checks the rational star and replays the fifteen trajectories from their [exact initial states](anc/trajectories.json).

Use Python 3.10 or later with `python-flint` 0.9.0. From the repository root, run

```sh
cd anc
python -B verify.py
```
