# retroC

**A minimal retrosynthetic analysis engine in pure C.**

## Overview

`retroC` is a lightweight tool for parsing molecular structures from [SMILES](https://en.wikipedia.org/wiki/Simplified_Molecular_Input_Line_Entry_System) notation and performing rudimentary retrosynthetic pathway exploration via subgraph pattern matching and bond disconnection.

The program represents molecules as sparse incidence graphs, matches user-defined transform patterns against target molecules, and applies bond-breaking operations to decompose complex structures into simpler precursors. Memory is managed through a custom arena allocator, avoiding the overhead of frequent heap allocations.

_WARNING_: This is a work in progress, do not attempt to use it in production!

## Features

- **SMILES parser** — Supports atoms (C, H, O, N, P, S), single/double/triple/quadruple bonds, branching, and ring closures.
- **Subgraph matching** — Identifies functional group patterns within target molecules using bond-level comparison.
- **Retrosynthetic transforms** — Applies user-defined disconnection rules (e.g., ester bond hydrolysis) to generate precursor fragments.
- **Arena allocation** — All memory is allocated from a single contiguous block, ensuring fast allocation and trivial cleanup.

## Build

```bash
make -B
```

## Usage

Define transforms and target molecules in `main()`, then run:

```bash
./out/retroc
```

The program will report which transforms match the target molecule and apply the corresponding bond disconnections.

## Limitations

- Implicit hydrogens are assumed but not explicitly enumerated.
- Subgraph matching is performed by bond comparison rather than full VF2 isomorphism; may yield false positives on symmetric structures.
- The DFS-based fragment partitioning (`molecule_broken_bond_dfs`) is currently a stub.
- No stereochemistry or charge handling.

## License

MIT

## Author

Márcio R. V. Neto
