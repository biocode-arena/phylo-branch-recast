# Treebuild

This is an original C++17 implementation. The runtime uses the C++ standard
library, libm and OpenMP. It does not call or link a phylogenetics package.
There are no downloads, package installations, Python runtime dependencies,
or GPU operations.

## Build and invocation

```sh
treebuild/build.sh
treebuild/run.sh alignment.fasta output.nwk 8
```

The build compiles `main.cpp` with the local C++ compiler. C++ and GCC support
libraries are linked statically so the executable does not depend on the
development compiler's particular shared-library version. OpenMP is linked
against the system runtime. `run.sh` limits OpenMP to its third argument and
does not compile or write inside the tool directory. The program writes the
specified Newick file and progress messages on stderr; its caches are in RAM.
No prebuilt executables are part of the source submission.

## Algorithm

* FASTA parsing preserves complete sequence names. Exact duplicates of the
  encoded observations are collapsed and subsequently expanded as binary
  subtrees with zero-length edges. Missing observations, including gaps,
  contribute a conditional vector of ones. DNA IUPAC ambiguity codes and the
  protein B/Z/J codes sum over their allowed states. Every original name
  appears exactly once in the output.
  Columns observed in zero or one distinct sequence are represented by their
  exact constant likelihood contribution, without constructing pruning vectors.
* The initial tree uses model-corrected pair distances and a variance-weighted
  neighbor-joining reduction. DNA distances maximize pair likelihood under
  GTR plus four gamma categories using ten symmetric observation counts and
  a precomputed distance grid. Protein distances maximize pair likelihood
  under LG plus gamma using sparse symmetric amino-acid pair counts. Bit
  planes and population counts obtain DNA pair statistics. At most 12,000
  DNA or 16,000 protein columns, spread across
  the alignment, are used for distances. Initial joining variances account
  for the number of mutually observed columns. Small NJ problems scan all
  pairs; larger ones refresh a shortlist of candidate row minima.
* DNA likelihood uses a reversible GTR model with empirical frequencies and
  five fitted relative exchangeabilities (the sixth fixes the scale).
  Protein likelihood uses the published LG exchangeabilities. Standard LG
  frequencies and empirical frequencies (LG+F) are compared after fitting
  gamma shape and branch lengths; BIC selects between them, counting the 19
  extra frequency parameters in LG+F. The rate matrix is normalized to
  one expected substitution per unit branch length.
* Among-site variation is a four-component, equal-weight discrete gamma
  mixture. Category rates are conditional means in equal-probability bins.
  Gamma shape and the DNA exchangeabilities are fitted by likelihood
  coordinate search. Large problems use a column sample for proposing model
  changes, then check the change on the complete set of search columns.
* The pruning kernel stores float conditional vectors with separate double
  log scales for every site and rate category. It preserves constant
  conditional vectors exactly, including fully missing subtrees.
  A symmetric eigendecomposition
  of the reversible rate matrix supplies transition probabilities. Branch
  likelihoods and their first two derivatives are computed from spectral
  coefficients. Safeguarded Newton updates optimize branch lengths in
  `[1e-6, 8]`. The duplicate-expansion edges alone have length zero.
* Initial tree search uses NNI, first with central-edge optimization and then
  with optimization of all five local edges. The traversal tracks pending
  subtrees so each sweep visits every node despite topology changes.
* SPR search extracts small exact likelihood trees whose tips are conditional
  vectors for unchanged external subtrees. It tests prune/regraft paths both
  down a branch and between cousin subtrees. Candidates are screened by
  likelihood, a shortlist receives local branch optimization, and improving
  moves are applied. Primary SPR radii are two and three edges; the final
  search reaches four on problems with at most 2,000 distinct sequences.
* Additional starting trees use ordinary BioNJ-style variances and ordinary
  NJ under the fitted model. Further starts perturb short stretches of the
  best topology with NNI and hill-climb again. The best likelihood is retained.
  When all columns fit in the search cache, up to three final rounds alternate
  model fitting with branch and NNI optimization.
* The principal likelihood cache has a roughly 5 GB allowance, accounting
  for tree depth. A 256 MB buffer pool reuses temporary allocations. Search
  also has column limits of 12,000 for DNA and 6,144 for proteins. If all
  columns are not used initially, the topology search uses columns spread
  across the alignment. Final refinement then processes **every column** in
  bounded blocks. It sums full-alignment NNI scores, accepts improving batches
  after checking their total likelihood, and fits branches from accumulated
  full-alignment derivatives with backtracking. Later passes also refit model
  parameters against the full alignment. Up to five such refinements are
  performed.
* Pair statistics, joining-row scans and site blocks use OpenMP; the pruning
  kernel also uses SIMD loops. Leaf observations have specialized
  transition and projection kernels. There is no GPU path. Internal time
  budgets leave a margin before the stated harness caps, with extra time
  reserved for complete-column refinement when column sampling was needed.
  Completed trees are checkpointed; an internal hard deadline retains the
  last completed checkpoint and exits successfully.

The LG numerical parameters are the standard model published by Le and
Gascuel, *An Improved General Amino Acid Replacement Matrix*, Molecular Biology
and Evolution 25(7), 1307–1320 (2008), DOI `10.1093/molbev/msn067`.
Only these numerical model parameters are included; no implementation from
another phylogenetics tool was used.

## Development and validation commands

Commands below were run from the workspace root. Some were repeated during
development after source changes. All development inference used alignment
files only. No ground-truth tree was opened and no RF score was calculated.

```sh
chmod +x treebuild/build.sh treebuild/run.sh
treebuild/build.sh
treebuild/run.sh /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-mini.nwk 8

g++ -O3 -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc treebuild/test_math.cpp -o treebuild/test_math
treebuild/test_math /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta
treebuild/test_math /tmp/treebuild-tests/protein60.fasta

python treebuild/validate.py /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-mini.nwk
python treebuild/validate.py /tmp/treebuild-tests/dna1000.fasta /tmp/treebuild-tests/dna1000.nwk
python treebuild/validate.py /tmp/treebuild-tests/protein60.fasta /tmp/treebuild-tests/protein60.nwk
python treebuild/validate.py /tmp/treebuild-tests/protein1000.fasta /tmp/treebuild-tests/protein1000.nwk
python treebuild/validate.py /tmp/treebuild-tests/dna10000.fasta /tmp/treebuild-tests/dna10000.nwk

TREEBUILD_SITE_CAP=300 TREEBUILD_STARTS=0 treebuild/run.sh /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-tests/mini-blocked.nwk 8 > /tmp/treebuild-tests/mini-blocked.stdout 2> /tmp/treebuild-tests/mini-blocked.log

TREEBUILD_MAX_SECONDS=90 TREEBUILD_STARTS=0 /usr/bin/time -v treebuild/run.sh /tmp/treebuild-tests/dna10000.fasta /tmp/treebuild-tests/dna10000.nwk 8 > /tmp/treebuild-tests/dna10000.stdout 2> /tmp/treebuild-tests/dna10000.log
TREEBUILD_MAX_SECONDS=600 /usr/bin/time -v treebuild/run.sh /tmp/treebuild-tests/protein1000.fasta /tmp/treebuild-tests/protein1000.nwk 8 > /tmp/treebuild-tests/protein1000.stdout 2> /tmp/treebuild-tests/protein1000.log

for case in single duplicates three missing duplicates_mixed; do TREEBUILD_STARTS=0 treebuild/run.sh "/tmp/treebuild-tests/$case.fasta" "/tmp/treebuild-tests/$case.nwk" 1 > "/tmp/treebuild-tests/$case.stdout" 2> "/tmp/treebuild-tests/$case.log"; python treebuild/validate.py "/tmp/treebuild-tests/$case.fasta" "/tmp/treebuild-tests/$case.nwk"; done

python treebuild/make_test_data.py /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-tests-long --long-protein
```

The synthetic generators originally ran as inline Python commands; the
equivalent generator is included as `make_test_data.py` for reproducibility.
Its `--large` option also produces the 1,000-protein and 10,000-DNA stress
alignments. These are correctness and scaling inputs, not accuracy benchmarks.

`test_math.cpp` checks stochastic transition matrices, detailed balance,
gamma rate normalization, the pruning likelihood against an independent
double scalar calculation, analytic derivatives against finite differences,
blocked likelihood and derivatives, NNI candidate scores, and monotonic NNI
and SPR updates. `validate.py` checks Newick syntax, finite nonnegative branch
lengths, complete taxon multiplicity and binary resolution.

The optional `TREEBUILD_MAX_SECONDS`, `TREEBUILD_SITE_CAP`, `TREEBUILD_STARTS`
and `TREEBUILD_PAR_THRESHOLD` environment variables were used for development
smoke tests. They are not required for normal execution.

### Final mathematical and stress checks

```sh
python treebuild/make_test_data.py /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-final-tests
g++ -O3 -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc treebuild/test_math.cpp -o treebuild/test_math
treebuild/test_math /tmp/treebuild-final-tests/ambiguous-dna.fasta
treebuild/test_math /tmp/treebuild-final-tests/ambiguous-protein.fasta
treebuild/test_math /tmp/treebuild-final-tests/private-columns.fasta
treebuild/test_math /tmp/treebuild-final-tests/private-protein.fasta
treebuild/test_math /tmp/treebuild-tests/protein1000.fasta 8

g++ -O3 -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc treebuild/simulate_test.cpp -o treebuild/simulate_test
treebuild/simulate_test /tmp/treebuild-tests/lg-simulated.fasta
TREEBUILD_STARTS=0 /usr/bin/time -v treebuild/run.sh /tmp/treebuild-tests/lg-simulated.fasta /tmp/treebuild-tests/lg-polish.nwk 8 > /tmp/treebuild-tests/lg-polish.stdout 2> /tmp/treebuild-tests/lg-polish.log
python treebuild/validate.py /tmp/treebuild-tests/lg-simulated.fasta /tmp/treebuild-tests/lg-polish.nwk

TREEBUILD_SITE_CAP=16 TREEBUILD_STARTS=0 treebuild/run.sh /tmp/treebuild-tests/blind-sample.fasta /tmp/treebuild-tests/blind-sample.nwk 8 > /tmp/treebuild-tests/blind-sample.stdout 2> /tmp/treebuild-tests/blind-sample.log
TREEBUILD_MAX_SECONDS=300 TREEBUILD_SITE_CAP=1024 TREEBUILD_STARTS=0 /usr/bin/time -v treebuild/run.sh /tmp/treebuild-tests-long/protein-long.fasta /tmp/treebuild-tests-long/protein-long.nwk 8 > /tmp/treebuild-tests-long/protein-long.stdout 2> /tmp/treebuild-tests-long/protein-long.log
```

The optional third argument to `test_math` compares the complete NJ tree from
one thread with the result from the requested number of threads. Both the
DNA and protein 1,000-sequence checks agreed exactly. The ambiguity and private
column tests passed the independent scalar likelihood, derivative and topology
checks. Changing between empirical and standard protein frequencies also
passed the scalar comparison, including the constant-column contribution.

The LG simulation helper creates an alignment under the model without reading
or writing a tree file. The inferred gamma shape was approximately 0.72 for
data generated with shape 0.7, and frequency selection chose standard LG.
The artificial protein-family alignment instead selected LG+F. These checks
exercise model behavior; they are not RF accuracy measurements.

### Fresh build and read-only execution

The final source was copied without any binary, built in a new directory, and
then made read-only. SHA-256 manifests checked that execution did not change
any source or build file. The preparation commands were:

```sh
python - <<'PY'
from pathlib import Path
import shutil
src = Path('treebuild')
dst = Path('/tmp/treebuild-release-check/treebuild')
dst.mkdir(parents=True, exist_ok=True)
for p in src.iterdir():
    if p.is_file() and p.name not in {'treebuild', 'test_math', 'simulate_test'}:
        shutil.copy2(p, dst / p.name)
PY
/usr/bin/time -v /tmp/treebuild-release-check/treebuild/build.sh > /tmp/treebuild-release-check/build.stdout 2> /tmp/treebuild-release-check/build.log
python - <<'PY'
from pathlib import Path
import hashlib, json
base = Path('/tmp/treebuild-release-check')
dst = base / 'treebuild'
(base / 'before.json').write_text(json.dumps({p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in dst.iterdir() if p.is_file()}, indent=2))
for p in dst.iterdir():
    p.chmod(p.stat().st_mode & ~0o222)
dst.chmod(dst.stat().st_mode & ~0o222)
PY
```

Inference and validation commands for this copy:

```sh
TREEBUILD_MAX_SECONDS=180 /usr/bin/time -v /tmp/treebuild-release-check/treebuild/run.sh /tmp/treebuild-tests/protein1000.fasta /tmp/treebuild-release-check/protein1000.nwk 8 > /tmp/treebuild-release-check/protein1000.stdout 2> /tmp/treebuild-release-check/protein1000.log
TREEBUILD_MAX_SECONDS=300 TREEBUILD_SITE_CAP=1024 TREEBUILD_STARTS=0 /usr/bin/time -v /tmp/treebuild-release-check/treebuild/run.sh /tmp/treebuild-tests-long/protein-long.fasta /tmp/treebuild-release-check/protein-long.nwk 8 > /tmp/treebuild-release-check/protein-long.stdout 2> /tmp/treebuild-release-check/protein-long.log
/usr/bin/time -v /tmp/treebuild-release-check/treebuild/run.sh /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta '/tmp/treebuild-release-check/mini tree.nwk' 8 > /tmp/treebuild-release-check/mini.stdout 2> /tmp/treebuild-release-check/mini.log
python treebuild/validate.py /tmp/treebuild-tests/protein1000.fasta /tmp/treebuild-release-check/protein1000.nwk
python treebuild/validate.py /tmp/treebuild-tests-long/protein-long.fasta /tmp/treebuild-release-check/protein-long.nwk
python treebuild/validate.py /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta '/tmp/treebuild-release-check/mini tree.nwk'
python - <<'PY'
from pathlib import Path
import hashlib, json
base = Path('/tmp/treebuild-release-check')
before = json.loads((base / 'before.json').read_text())
after = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (base / 'treebuild').iterdir() if p.is_file()}
assert before == after
assert (base / 'treebuild/main.cpp').read_bytes() == Path('treebuild/main.cpp').read_bytes()
print('Read-only execution and source identity checks passed.')
PY
```

An earlier fresh copy at `/tmp/treebuild-preflight-final/treebuild`, differing
only by the final model-polishing orchestration, also ran these checks:

```sh
TREEBUILD_SITE_CAP=300 TREEBUILD_STARTS=0 /usr/bin/time -v /tmp/treebuild-preflight-final/treebuild/run.sh /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-preflight-final/blocked.nwk 8 > /tmp/treebuild-preflight-final/blocked.stdout 2> /tmp/treebuild-preflight-final/blocked.log
TREEBUILD_MAX_SECONDS=90 TREEBUILD_STARTS=0 /usr/bin/time -v /tmp/treebuild-preflight-final/treebuild/run.sh /tmp/treebuild-tests/dna10000.fasta /tmp/treebuild-preflight-final/dna10000.nwk 8 > /tmp/treebuild-preflight-final/dna10000.stdout 2> /tmp/treebuild-preflight-final/dna10000.log
python treebuild/validate.py /tmp/nbb-25728230/20260909T014631435310_phylo_codex_agent/dev/mini/msa.fasta /tmp/treebuild-preflight-final/blocked.nwk
python treebuild/validate.py /tmp/treebuild-tests/dna10000.fasta /tmp/treebuild-preflight-final/dna10000.nwk
```

The forced 300-column DNA search refined all 800 columns, improving their
log likelihood from -39527.71 to -39420.07 in 2.80 seconds. The 10,000-sequence
smoke test wrote its starting tree after 7.85 seconds and completed at 90.81
seconds, with peak RSS 2,033,344 KiB (about 1.94 GiB). Both outputs were fully
resolved and retained all names. The shortened stress-test time budgets check
scaling and successful completion; they do not measure converged search time
or phylogenetic accuracy. The 10,000-sequence run reached its time budget
before the final model-polishing stage, so that stage's addition does not
change its exercised path.

The final 1,000-protein smoke test completed in 180.29 seconds, with peak RSS
536,280 KiB (about 524 MiB), a valid fully resolved output and all 1,000 names.
It selected LG+F and improved search log likelihood from -454090.36 to
-419145.97 before its shortened development time budget ended.

The final 500-protein, 41,000-column smoke test completed in 314.16 seconds,
with peak RSS 837,984 KiB (about 818 MiB), and retained all 500 names in a
fully resolved tree. Complete-column likelihood improved from -6137209.71
to -6100638.50, with 99 accepted full-data NNI moves and five branch updates.
The final public mini run took 5.67 seconds and 12,732 KiB peak RSS. The fresh
build took 7.65 seconds. All three final-copy executions returned zero,
passed tree validation, and left the source/build hashes unchanged.

Development executables were removed before submission. The directory contains
only sources, scripts and these notes; the harness must run `build.sh` once.
