# Tessera Protein 0.1.0

## Algorithm

Tessera Protein aligns one family at a time on the CPU. Each distinct ungapped sequence starts as a separate row. Identical sequences share a row until output. Input names, file paths and reference data play no role in matching.

### Probabilities and scoring

For small families a track is one sequence. For a large family a track can represent the well-covered columns of a cluster alignment. For each track pair the program sums weighted alignment paths, then runs the recurrence in the opposite direction. The marginal for a match is the mass reaching the match times the mass starting with it, divided by the partition sum. A sweep processes anti-diagonals so the independent cells can use SIMD. Live states are rescaled together by powers of ten. The reverse pass reuses the array of local scores to store probabilities.

Single-residue scores start with a blend of Gonnet 250 log odds and a shorter-distance matrix. The latter was computed during development by balancing the odds against the amino-acid frequencies in profile.h, converting to transition probabilities, taking a fractional matrix power (0.64), and converting back to rounded log odds. The analogue at power 0.36 supplies profile pseudocounts. There are small local adjustments for turn compatibility and for similarity of seven-residue averages of helix and strand propensities. These are fixed heuristic scales. The tool does not predict secondary structures. B, Z, J, U and O score like N, Q, L, C and K respectively. Other unknown letters score with a neutral or background model. Output always uses the original residue symbols in uppercase.

The path weights include two affine gap states per direction. In natural log units the ordinary costs are 5 to open and 0.24 per additional position. The long-gap state starts at 8.6 and 0.08. Large length differences and long proteins flatten the long-gap slope and increase its opening cost. Turn-rich boundaries and boundaries beside existing insertions favour gap opening. Terminal gaps have their own opening cost of 2.5 and a much smaller extension cost starting at 0.015. The forward pass sums over possible endings on both outer edges.

### Consistency, guide tree and refinement

For match probabilities P and track lengths n and m, the primary distance is `1 − sqrt(sum(P²) / min(n,m))`. The guide tree blends size-weighted average linkage with 25% single linkage. Cluster weights increase sublinearly with membership and decrease with the number of close neighbours.

The initial sparse match library retains probabilities of at least 0.01 (0.015 above 32 tracks). A consistency pass combines direct evidence with products of match matrices through up to 18 other tracks, weighted by redundancy and similarity to both endpoints. Products use a pruned copy with at most eight strong entries per row, or five above 24 tracks. Only pairs supported by the original comparison are retained. There are two passes for 3–40 tracks and one above that.

At each merge the program projects weighted evidence onto columns. A dynamic program finds a monotone chain of supported matches. It keeps the best predecessor per diagonal and a prefix maximum over earlier columns. A diagonal change costs 0.1 times the mean row maximum scaled to the shorter profile length. Unsupported stretches are filled between the chosen matches. This objective permits long insertions without charging for every skipped residue a second time.

Refinement splits the alignment along guide-tree edges, removes columns empty on each side and realigns the two sides. Large trees use up to 32 splits, prioritizing uncertain branches and larger partitions. Realignment stays within 48 positions plus 2% of the longer width around the previous path. A small bonus of 0.01 times the same score scale favours retaining a previous match.

### Large families

An initial tree uses bit sets of full-alphabet triples and reduced-alphabet quadruples with a correction for chance overlap. When the total distinct length is below 125,000 residues, the distance also uses a bit-parallel longest common subsequence calculation. The preliminary tree uses 14% single linkage. Its cut prioritizes large, diverse subtrees. The outer probability comparison normally has at most 64 tracks, or 36 for more than 180 distinct sequences, with a further limit based on mean length.

Within a subtree a smaller probability calculation can resolve weak joins. Closely related rows and deeper subtrees use progressive profile alignment. Its match score is based on the log of a background-corrected dot product of smoothed amino-acid frequencies. The score is weighted by occupancy. The affine penalties distinguish internal and terminal gaps and allow cheaper openings near existing gaps. A diagonal band accelerates close joins and bounds large traceback tables.

Profile construction shares weight among repeated residue types at well-covered positions. As profile diversity rises, more of the empirical frequency distribution is retained. Columns with fewer than half the rows occupied are temporarily set aside. The final expansion finds the earliest feasible position for each aligned track column subject to every group's original spacing. It fits skipped segments next to their flanking anchors in their original order.

## Workflow

From a fresh copy, run `./build.sh` once. It compiles `main.cpp` with g++ in C++17 mode and writes `tessera` beside the scripts. Invoke `./run.sh input.fasta output.afa 8` with the requested number of CPU threads in place of 8. The script selects passive OpenMP waiting. Parallel regions share the thread limit and nested parallelism is disabled.

- `main.cpp` reads FASTA, removes gap symbols, handles duplicate sequences, and writes aligned FASTA with the input headers in input order.
- `matrix.h` contains the scoring alphabet and matrix data. `profile.h` prepares track features and gap weights.
- `guide.h` builds distances and guide trees. `groups.h` chooses the comparison scale, aligns independent subtrees and restores skipped columns.
- `merge.h` implements the preliminary affine profile alignment. `posterior.h` computes the pair probabilities. `consistency.h` propagates evidence, finds supported chains and refines the alignment.
- `tool.json` declares the CPU protein profile. There is no GPU stage, network dependency or external aligner.

Two optional environment variables support development comparisons. `TESSERA_GROUPS` caps the number of outer tracks. `TESSERA_REFINE=0` disables the edge refinement pass. Leave both unset for the default algorithm.

## References

- Chou and Fasman (1974), [Prediction of protein conformation](https://pubmed.ncbi.nlm.nih.gov/4358940/), for the idea of using local residue propensities. The scales in this tool are heuristic.
- Allison and Dix (1986), [A bit-string longest-common-subsequence algorithm](https://www.sciencedirect.com/science/article/pii/0020019086900918), for the bit-parallel recurrence.
- Henikoff and Henikoff (1994), [Position-based sequence weights](https://pubmed.ncbi.nlm.nih.gov/7966282/), for the profile weighting principle.
- Gonnet, Cohen and Benner (1992), [Exhaustive matching of the entire protein sequence database](https://pubmed.ncbi.nlm.nih.gov/1604319/), for the substitution model.
- Do et al. (2005), [ProbCons](https://genome.cshlp.org/content/15/2/330), for probabilistic consistency and expected accuracy.
- Roshan and Livesay (2006), [Probalign](https://academic.oup.com/bioinformatics/article/22/22/2715/197384), for partition-function match probabilities.
- Do et al. (2006), [CONTRAlign](https://ai.stanford.edu/~chuongdo/papers/contralign.pdf), for context-dependent gap costs and two affine length scales.
- Söding (2005), [Protein homology detection by HMM–HMM comparison](https://doi.org/10.1093/bioinformatics/bti125), for background-corrected profile comparison.

The implementation was written for this task. These publications informed the algorithms. The program does not include any external alignment implementation.

## Development results

The only inputs used for checks were the eight supplied families under `../dev/mini`. Scores use `score_run` from `../score.py` across 832 reference core columns. Development results are in-sample because the same families guided algorithm and parameter choices.

### Measurements

The table gives family means and the median of seven summed wall times. Each repetition ran eight sequential `run.sh` invocations, one per family with eight threads. Each time includes process creation, reading and writing FASTA, and waiting for process exit. Scoring, compilation and directory creation are excluded. Peak RSS is the maximum Linux `wait4` reading for any single invocation across all seven repetitions of each mode. Scores were identical across repetitions.

| Configuration | TC | SP | Median seconds | Peak RSS (KiB) |
|---|---:|---:|---:|---:|
| Default | 0.542982 | 0.753085 | 0.1454 | 24,928 |
| No edge refinement | 0.545173 | 0.747778 | 0.1144 | 24,588 |
| Four outer groups at most | 0.512258 | 0.716996 | 0.1123 | 17,068 |

The default summed wall times ranged from 0.1378 to 0.1772 seconds. Refinement improved SP and recovered more complete columns in BB11003, BB11004 and BB11005. It lost three complete columns in each of BB11006 and BB11007, giving a slightly lower mean TC and a higher runtime. I retained refinement by default for its pair recovery and its ability to revisit early tree joins. With only eight families, this is a judgement call. The four-group experiment exercises the clustered algorithm on small families. It cannot estimate speed or accuracy at 1,000 sequences.

| Family | Exact / scored columns | TC | SP | Median ms |
|---|---:|---:|---:|---:|
| BB11001 | 57 / 57 | 1.00000 | 1.00000 | 5.49 |
| BB11002 | 0 / 17 | 0.00000 | 0.61134 | 9.16 |
| BB11003 | 160 / 247 | 0.64777 | 0.78003 | 14.28 |
| BB11004 | 117 / 184 | 0.63587 | 0.75543 | 13.41 |
| BB11005 | 26 / 88 | 0.29545 | 0.62388 | 53.26 |
| BB11006 | 20 / 48 | 0.41667 | 0.60714 | 15.97 |
| BB11007 | 90 / 142 | 0.63380 | 0.85094 | 22.18 |
| BB11008 | 35 / 49 | 0.71429 | 0.79592 | 11.13 |

### Exact development commands

I worked from `work/`. During development I used `align/build.sh` after source edits. I tried progressive profile scoring, partition probabilities, alternative gap and consistency parameters, refinement and grouping. I checked the final source with the following temporary scripts in `work/`. They are reproduced here so the checks can be run without any other development files. The benchmark calls the build and run scripts directly.

```sh
cat > measure.py <<'PY'
import os, runpy, statistics, subprocess, sys, time
from pathlib import Path

sc = runpy.run_path("../score.py")
dev = Path("../dev/mini")
out = Path(sys.argv[1])
elapsed, rss = [], []
items = sorted(dev.iterdir())
for _ in range(7):
    sample = []
    for fam in items:
        path = out / fam.name / "out.afa"
        path.parent.mkdir(exist_ok=True, parents=True)
        start = time.perf_counter()
        proc = subprocess.Popen(["fresh/run.sh", fam/"in.fasta", path, "8"])
        pid, status, usage = os.wait4(proc.pid, 0)
        sample.append(time.perf_counter()-start)
        proc.returncode = os.waitstatus_to_exitcode(status)
        assert proc.returncode == 0
        rss.append(usage.ru_maxrss)
    elapsed.append(sample)
    score = sc["score_run"](dev, out, dev, None)
    assert not score["failed"], score
    if len(elapsed) == 1:
        initial = score
    assert score == initial
print(score)
for index, fam in enumerate(items):
    a = sc["_read_afa"](out / fam.name / "out.afa")
    b = sc["_read_afa"](fam / "ref.fasta")
    cp, rp, cc, rc = sc["_family_q_tc"](dict(a), b, fam)
    med = statistics.median(s[index] for s in elapsed)
    print(f"{fam.name} {cc}/{rc} {cc/rc:.5f} {cp/rp:.5f} {med*1000:.2f} ms")
times = [sum(s) for s in elapsed]
print(times)
print("median", statistics.median(times), "peak KiB", max(rss))
PY
cat > verify.py <<'PY'
from pathlib import Path
import sys,runpy,subprocess,os
score=runpy.run_path('../score.py')['score_run']
dev=Path('../dev/mini')
runner=sys.argv[1]
for groups in (0,1,2,3,4,5,6,8,11):
    for threads in (1,8):
        out=Path(f'check-{threads}')
        env=dict(os.environ,OMP_WAIT_POLICY='PASSIVE')
        if groups:env['TESSERA_GROUPS']=str(groups)
        for f in sorted(dev.iterdir()):
            dest=out/f.name/'out.afa'
            dest.parent.mkdir(parents=True,exist_ok=True)
            subprocess.run([runner,f/'in.fasta',dest,str(threads)],env=env,check=True)
            if threads==8:assert dest.read_bytes()==(Path('check-1')/f.name/'out.afa').read_bytes(),(f,groups)
        result=score(dev,out,dev,None)
        assert not result['failed'],result
    print(groups, result['tc'],result['sp'],flush=True)
PY

align/build.sh
g++ -std=c++17 -O1 -fopenmp -march=native -D_GLIBCXX_ASSERTIONS -fsanitize=address,undefined -fno-omit-frame-pointer -g align/main.cpp -o sanitize
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 python verify.py ./sanitize

mv align/tessera checked-tessera
cp -R align fresh
fresh/build.sh
python measure.py dev-output
TESSERA_REFINE=0 python measure.py no-refine-output
TESSERA_GROUPS=4 python measure.py four-group-output
python verify.py fresh/run.sh
python - <<'PY'
import runpy
from pathlib import Path

score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("dev-output"), dev, None))
PY
```

The final scorer returned `failed=False`, TC 0.5429815734847441, SP 0.7530853283098997, eight families and 832 scored columns. The one- and eight-thread runs produced byte-identical FASTA for every family in the default mode and all eight forced group limits. Both the fresh build and the instrumented build passed these checks. No address or undefined-behaviour diagnostic appeared. Leak detection was disabled and leaks were not measured.

## Limits

A progressive subtree can preserve an early alignment error. A sparse posterior cutoff can discard the correct match in a divergent region. Repeated domains can match the wrong copy. In particular, the default development run recovered no complete core column in BB11002. Sparse insertions inside clusters get less evidence than columns represented in the outer tracks.

The dense pair calculation is quadratic in track lengths. Local and outer comparisons have separate limits on total track length and the largest pair product. Beyond these limits the program uses affine progressive alignment. At more than 5,000 residues in a single sequence it uses this path for the full family. Very long sequences can lose off-diagonal matches due to memory bounds and very weak path weights can underflow.

Hidden-family quality, runtime and memory were not measured. The supplied development set contains at most 14 rows per family. The 1,000-row workload, high track counts and large-input safeguards cannot be characterized from this sample. No reference program was run, so there is no measured comparison against other tools.
