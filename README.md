# PC-90157 · 32 fermions in 58 orbitals

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers.

The [submission folder](submission/) contains the [complete proof](submission/proof.pdf), [source](submission/proof.md), [six integer certificates](submission/certificate.json), both exact verifiers and a [separate archive of the 17 historical records](submission/legacy/). The paper applies the through-30 theorem from the main statement of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). It is independent of the extensions in the comments and of all higher-particle conclusions.

For any complex 32-fermion state in 58 orbitals and every even nontrivial reduction, the pairing state gives the greatest possible largest eigenvalue. The proof determines the maximum and classifies equality for all fifteen ordered cuts. The general conjecture is open.

## Verification

Use Python 3.10 or later with assertions enabled. From this directory run

~~~sh
sh run.sh
~~~

This uses only the Python standard library. The first two commands in the script check the complete six-record proof, using respectively raw traces and transfer coordinates. The third checks the comparison order, combinatorial identities and negative controls. The fourth is the optional historical calculation. For the latter only the selected data at 58 orbitals are included. Use its single driver as described in [legacy/README.md](submission/legacy/README.md).

For an optional numerical check with NumPy run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B submission/fock.py
~~~

See [recorded checks](check_output.txt), [numerical tests](fock.txt), [log](log.md) and [selected operations](trace/actions.jsonl). To typeset, use Pandoc and pdfLaTeX with AMS fonts.

~~~sh
pandoc -s --number-sections -V fontfamily=amsfonts submission/proof.md -o submission/proof.pdf
~~~
