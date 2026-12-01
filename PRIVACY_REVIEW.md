# Privacy and provenance — preliminary public-export review

The author's original historical ZIP archives contained references to the original personal account/private research repository in four text files:

- `historical/first_round/README_resultados.txt`
- `historical/first_round/make_figures.py`
- `historical/first_round/method_and_results.json`
- `historical/alpha_sweep/README.md`

The prepared **public draft** replaced only account/repository-identifying strings in those public copies. It did **not** change solver formulas, data rows, search outcomes or parameter values. The underlying original archives were retained separately and should **not** be uploaded unchanged to a public repository without further privacy review.

The preliminary scan found no obvious account email addresses, token patterns or absolute home directories in the inspected text. Four archived PNGs contained conventional Matplotlib/DPI text metadata.

**Not an anonymity guarantee:** Git author names/emails, organization membership, previous publications and uninspected upstream assets can disclose identity. Re-check files and commit metadata before publishing. Any privacy-redacted file must have its original and public digests recorded in the complete dataset manifest.
