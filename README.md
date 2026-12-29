# 1D φ⁴ lattice

Metropolis simulation of a scalar field in a double-well potential, on 100 sites with periodic boundaries. With m² = -4 and λ = 1 the two minima are at φ = ±2.

A one-dimensional lattice can also be solved exactly with the transfer matrix, so I used that to test the code. `check_exact.py` gives ⟨φ²⟩ = 3.75, and the simulation gives 3.73 after 100,000 sweeps. Other random seeds land between 3.67 and 3.75, mostly a bit low. The field starts at zero, and the walls between regions at +2 and -2 take a long time to disappear. Runs ten times longer that start at φ = 2 agree with the exact value to within 0.3%.

![Average field](phi_average.png)

The same slow walls show up in the average field, which should be flat and is not. A cluster update would fix this better than a longer run.

There is no phase transition in one dimension, so this is only a test case.

```
root -l -b -q phi4_lattice.c
python check_exact.py          # needs numpy
```
