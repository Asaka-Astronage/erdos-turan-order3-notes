# Rounding the twisted cubic with a different lattice cell

For $3p$ points in the three-dimensional space over the field of order $p$, this draft improves the asymptotic variance upper estimate from 157.507875 to below 157.148969 when there is no plane occupancy constraint. The proof uses a lattice cell and a lower bound for its sixth Fourier moment. It leaves open the simultaneous coverage and plane constraints. [Argument and prior work](ET.md) · [Original variance problem](../REPORT.md)

**Verification.** Grade B scope for the asymptotic argument and grade C for the finite examples. The cell calculation uses rational arithmetic for 15,625 frequencies. A matched comparison on eight primes, 80 trials each, improved the mean variance at seven primes. The transfer to the asymptotic statement is a paper argument. A separate ChatGPT referee decision, external peer review and Lean verification of the transfer remain unrecorded.

Run `python3 -IB checks/et_cell.py` and `python3 -IB checks/paired.py --mac-ref ../rounded_witnesses.jsonl` here with Python 3.10+, NumPy and a C++17 compiler. [Rational certificate](logs/et_cell.txt) · [Paired trials](logs/paired.txt)
