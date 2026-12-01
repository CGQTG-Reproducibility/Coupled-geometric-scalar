# Manuscript code and data availability statement (for authors)

**Release condition:** use this text in a submitted/public manuscript only after PR #1 is merged into `main`, the release/tag and license are selected, the figure-to-source mapping has been checked against the exact final manuscript, and public author metadata have been reviewed.

## Suggested LaTeX (English)

```latex
\paragraph{Code and data availability.}
The Python programs, initial conditions, and numerical datasets supporting
the homogeneous $F_1$ and $F_2$ geometric--scalar inflation analyses are
available at
\url{https://github.com/CGQTG-Reproducibility/Coupled-geometric-scalar}.
The repository provides the original compressed trajectory datasets,
the data underlying the displayed background diagnostics and figures,
the archived numerical-search records, and the corresponding source
programs and validation scripts. The README documents the software
requirements and the command \texttt{python reproduce\_all.py}, which
verifies the archived inputs, re-integrates the ten representative
$F_1/F_2$ trajectories, performs a second background-solver comparison,
and regenerates the principal homogeneous plots. The original source
data and dynamical reintegrations underlying the energy-fraction
panels are also checked separately. The archived parameter-search
results can be inspected without repeating the full stochastic
search. The conditional $n_s$--$r$ plots are first-order
GR-based background proxies, not predictions for the coupled
theory's primordial perturbation spectra.
```

The versioned release commit/DOI may be added when established; do not claim that a DOI or final release tag already exists. The archived trial records (1169 + 4012) are *historical data*, not newly rerun stochastic optimization.
