# Verification supplement

Run these commands from the archive root with Python 3 and assertions enabled.

    python3 compact/factored.py
    python3 verify15.py
    python3 compact/wirecheck.py
    python3 scan/shadowcheck.py
    python3 scan/substitution.py

The first two commands independently expand the factored polynomial in the
paper and the underlying sixteen contractions. The scaled totals are
−15257631744 in undoubled units and −30515263488 in doubled units. The other
commands check copy deletion, shadow sums, qutrit correlation weights, and
Scott endpoint recurrences. These checks use only the Python standard library.

The rational feasibility checks below require NumPy. The first also requires
a C++17 compiler (g++) and the GMP development libraries.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 scan/separate15.py
    python3 discovery/check11.py 11 3

For fifteen qutrits, the two assignments satisfy the 295 ordinary and
408 transposed matrix tests, respectively. For eleven qutrits, the single
assignment has 1,241 nonnegative principal minors across 303 matrices.
These are formal assignments of the relevant moments.

Optional local controls use NumPy.

    python3 local_check.py
    python3 scan/matrix_checks.py
    python3 scan/ame62.py

The first checks the permutation and partial-transpose identities. The
second tests the Frobenius norm identity on numerical examples. The last
checks the six-qubit AME control and its endpoint moments.

No command runs the original witness-discovery optimization.

Dimension-four comparison (C++17 with GMP, NumPy). From the archive root:

    cd scan && g++ -std=c++17 -O3 three.cpp -lgmpxx -lgmp -o three && python3 census.py

For each local dimension from 2 to 9 it first prints the minimum two-copy
shadow numerator at both Scott endpoints. For d=4 it then lists every length
up to 39 that is excluded by the shadow inequalities or Scott's bound and, for
each of the 22 remaining lengths, checks one rational assignment against all
ordinary and transposed matrix tests together. All 29606 matrices pass, about
15 seconds in total.

Note: This repo is distilled from a larger research repository that will be made public in the future with its own research article.
