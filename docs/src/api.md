```@meta
CurrentModule = PhasePoly
```

# API Reference

```@contents
Pages = ["api.md"]
Depth = 3
```

## Module Overview

```@docs
PhasePoly
```

## Simulation & State Types

```@docs
simulate
AbstractPhasePolyState
AffinePhaseState
BranchSumState
ContractionState
```

## Observables, Amplitudes & Statevector

```@docs
expect
single_qubit_expectations
amplitude
statevector
```

## OpenQASM 2.0

```@docs
load_qasm
parse_qasm
```

## Re-exported `SparseArrays` Utilities

For convenience when inspecting [`statevector`](@ref) results without a separate
`using SparseArrays`, `PhasePoly` re-exports:

- `SparseVector`
- `nnz`
- `findnz`

## Index

```@index
```
