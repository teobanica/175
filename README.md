# Entropy, order and random fields in platinum crystals

**Claude and Banica**, January 2027

In platinum only the isotope 195, which is 33.8% of the atoms, has a nuclear spin, and this spin is 1/2. So we have spins 1/2 at random places, on a crystal where each atom has 12 neighbors. The coupling J between neighbors was measured in the 1960s, but not its sign, and no order was found, down to 0.3 microkelvin. We study the order of these spins, after silver, cadmium and mercury.

Main results:

- For a ferromagnet with spins 1/2, at any places, the entropy per spin differs from its limit at zero temperature by at most a constant times the square root of T/|J|. The limit is computed by counting the clusters.
- When the concentration goes to the percolation threshold, the part of the entropy to be removed for having the order goes to about 77%.
- By simulating random permutations, for a ferromagnetic coupling natural platinum should order at about 0.047 microkelvin, after removing about 67% of the entropy, and the pure isotope at 0.38 microkelvin. For an antiferromagnetic coupling the same holds at negative temperatures.
- Dario, Harel and Peled proved that for classical spins, in Gaussian random fields which are invariant under rotations, the magnetization in a small uniform field h is at most of order h^(1/4). We prove this for spins 1/2 at random places, with an explicit constant, and for fields coming from Gaussian sources.
- When the sources are at random places too, at positive temperature, the magnetization still goes to 0 with h, provided that the moments do not have a fixed size.
- The atoms of iron create such random fields. With 11 parts per million, half of the nuclei are in a field which is bigger than the coupling. The domains should be much bigger in the metal enriched in the isotope 195, after removing the iron.
- The echo depends on the sign of J, and the curves measured in 1964 give a weak evidence for an antiferromagnet. In natural platinum the first term which depends on the sign is almost 0.

What is left open is mainly the case of moments of fixed size, the order in the presence of the magnetic forces, the sign of J, and the antiferromagnet at positive temperatures.

## Contents

The paper, as .pdf and .tex, and the programs, in Python and C.

| File | Content | Section |
|---|---|---|
| `clusters.py` | the clusters of spins, and the entropy at zero temperature | 1, 3 |
| `echo.py` | the echo in the alloys, for a powder and for a crystal | 1, 8 |
| `moments.py` | test of the formulas for the moments of the line, for 5 spins | 2 |
| `line.py` | the exact moments of the line for the crystal of platinum | 2 |
| `uniform.py` | the constants in the bound for the entropy, and a test on 60 graphs | 3 |
| `exchange.c`, `check_exchange.py` | random exchanges for the ferromagnet, and an exact test on 8 atoms | 4 |
| `runs.py`, `analysis.py` | all the simulations, then the ordering temperatures, the entropy and the cooling fields | 3, 4, 5 |
| `entropy.txt`, `order.txt`, `near.txt`, `sizes.txt` | the results of the simulations | 3, 4 |
| `check_twist.py` | test of the inequality with slow rotations, for 6 spins | 6 |
| `iron.py` | the field of the iron on the nuclei | 7 |
| `stiffness.py` | the energy needed for turning slowly the spins | 7 |
| `domains.py` | the size of the domains coming from the iron | 7 |
| `axes.py` | the part of the energy which depends on the direction | 7 |
| `check_sign.py` | the part of the echo which depends on the sign of J | 8 |
| `sign.py` | comparison with the curves measured in 1964, for the 2 signs | 8 |

## Running the code

Python 3 with numpy and scipy, and a C compiler. For instance `python3 clusters.py`. All the files should stay in the same folder.

The program `exchange.c` is compiled with `gcc -O3 -march=native -o exchange exchange.c -lm`, and this must be done before running `check_exchange.py` and `runs.py`. Here are some other examples:

- `python3 analysis.py` for the ordering temperatures and the entropy, from the stored results.
- `python3 runs.py sizes > sizes.txt` for making again one of the files with results, and the same with `entropy`, `order` and `near`. These are longer computations.

