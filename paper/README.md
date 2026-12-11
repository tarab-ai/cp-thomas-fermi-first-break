# Paper: The first break of the n + l rule in the Thomas-Fermi atom, and a tail correction to the s-state thresholds

Files: `paper.tex`, `paper.pdf`. Code: `../code/`.

## Sources
- Working notes: claude-thinking-space notes 319 (eighth round, items 13-14), 321, 323; code/atom/tf6.py, tf7.py.
- Perreault, Zenodo 10.5281/zenodo.24542256 (paper.md:184, Proposition E2).

## Additions not in the notes
- Independent code (`code/thresholds.py`): inward shooting for Sommerfeld's c1, node counting plus root-finding for the thresholds, the closed form for T_ν.
- The order check over all 36 subshells with n + l ≤ 11.

## Checks
- c1 = -13.27097384 (note: -13.27097385); κ(0) = 1.658653202; thresholds 11s 312.813, 7h 309.059, inside Perreault's brackets; s remainders × Z^(1/3) -0.0339 ... -0.0327 (note: -0.0339 ... -0.0329); E_s = 0.126726, T_s = 0.063053.
- Not certified (double precision). The finite-part step of the derivation is not proved.

## Prior-work search
Read: Perreault (paper and repository); Bjerg-Solovej arXiv 2406.19839; Bjerg-Fournais-Hearnshaw-Solovej arXiv 2506.14227; Schwinger-Englert arXiv 1807.10109; Englert arXiv 1907.04751; Lobashev-Trunov arXiv 0710.5400; Belokolos arXiv 1706.02535. Abstracts only: Englert-Schwinger PRA 32, 26/36/47 (1985). Not obtained: Englert, Semiclassical Theory of Atoms, LNP 300 (1988), ch. 4-5; Fermi 1928. Classification: 7h before 11s is a REDISCOVERY (Perreault). The T_ν term is UNSETTLED, leaning new.
