# Manuscript code and data availability statement (for authors)

**Citation practice:** the public numerical package can be referenced after integration into `main`, using an immutable full commit SHA (rather than a moving branch). The author has confirmed that Section VI scientific programs, numerical data and figures are frozen. Exact final manuscript table/caption mapping should be checked as an editorial step. The owner has accepted existing public commit metadata. Licensing of historical contributed material is not a prerequisite to transparent scientific access, but reuse rights should not be assumed without a license.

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

Record the full merged commit SHA in a versioned citation or supplement once known. A DOI and final release tag are optional and have not yet been established. The archived trial records (1169 + 4012) are *historical data*, not newly rerun stochastic optimization.
