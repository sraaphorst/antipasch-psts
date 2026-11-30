# APPSTSGenerate

APPSTSGenerate is a C23 command-line program that generates anti-Pasch partial
Steiner triple systems (PSTS) up to isomorphism. A PSTS is a collection of
three-point blocks in which each pair of points occurs in at most one block.
The program uses backtracking and canonicity checks to find designs, then
reports each design's automorphism group size, number of distinct mitres, and
number of distinct labeled designs.

The executable runs locally in one process on one thread; large searches can
be split across several processes (see [Environment variables](#environment-variables)). No server, network
connection, or Python runtime is required to run the generator.

The complete classifications of maximal anti-Pasch PSTS(16) (17,223
isomorphism classes) and PSTS(17) (921 classes) come from dedicated searches
in [`leave-search/`](leave-search/README.md), with their catalogues and
independent checkers.

## Requirements

- CMake 3.21 or newer.
- A C23 compiler and its build tools: GCC 13 or newer, or Clang 19 or newer
  (Apple Clang from Xcode 16.3 or newer). MSVC does not support C23 yet, so on
  Windows use Clang.
- Python 3 to run the CLI regression tests (optional for building and running
  the executable).

CMake is the only supported build entry point. It can generate build files for
Ninja, Make, Visual Studio, or another available backend.

## Build and run

From the repository root:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
./build/antipasch_psts -ist 9
```

These commands use a separate `build` directory. With a multi-configuration
backend such as Visual Studio, the executable is in the configuration
subdirectory; for example, on Windows run:

```powershell
.\build\Release\antipasch_psts.exe -ist 9
```

The `--parallel` build option compiles source files concurrently; the generator
itself runs sequentially.

For CLion, open the repository as a CMake project using `CMakeLists.txt`, choose
a Release or Debug CMake profile, and build the `antipasch_psts` target. No IDE
settings need to be checked into the repository.

## Output and search behavior

The 9-point example produces this design line, followed by statistics and CPU
time because `-s` and `-t` were selected:

```text
Design 9-1: 012 034 056 078 135 147 168 238 246 257 367 458 (automsize: 432, mitres: 36, #DistDesigns: 840)
```

Designs are numbered `v-1`, `v-2`, and so on in reporting order, starting at
1 for each invocation. Each block is three adjacent point symbols; spaces
separate blocks. Point labels are zero-based: `0`–`9` represent points 0–9,
`a`–`z` represent 10–35, `A`–`Z` represent 36–61, and `+` and `/` represent
62 and 63. For example, `{0, 9, 10}` becomes `09a`, and `{7, 10, 13}`
becomes `7ad`. Symbols are case-sensitive.

`automsize` is the size of the design's
automorphism group, and `mitres` is its number of distinct five-block mitre
configurations. A mitre consists of three blocks `{a,b,c}`, `{a,d,e}`,
`{a,f,g}` through a centre `a`, and transversals `{b,d,f}` and `{c,e,g}`,
on seven distinct points. Each configuration is counted once, even when
contained in a larger design.

`#DistDesigns` is `v! / automsize`, the number of distinct labeled designs in
this isomorphism class by the orbit-stabilizer theorem. Labeled counts and
the final total use comma thousands separators, such as `87,178,291,200`. Before reporting a
design, the program checks that the group size is positive and divides `v!`
exactly; a violation prints an error and terminates with a nonzero exit status.
Counts use exact integer arithmetic with no extra library dependency, including
for point counts above 20 where the factorial exceeds `uint64_t`.

The last line of a successful search is `Total #DistDesigns: N`, summing the labeled counts of
all reported designs, independently of `-s`. For STS(9), this is 840. A search
with no designs reports zero. The total includes any smaller designs printed
before the lower block bound increases; it is a total over the reported
classes, not just those with the final maximum block count.

The default replication and block bounds depend on the point count. As larger
designs are discovered, the search raises its lower block bound; previously
printed smaller designs remain in the output. Some bounds admit no designs,
in which case no numbered design lines are printed. Large searches can take
substantial time.

## Command-line options

Run `./build/antipasch_psts --help` for the options enabled in your build.
Short flags can be combined, as in `-ist`.

| Option | Meaning |
| --- | --- |
| `-r N`, `-R N` | Lower and upper replication bounds (blocks per point). |
| `-b N`, `-B N` | Lower and upper bounds on the number of blocks. |
| `-C RANGE` | Zero-based rows on which to check canonicity. |
| `-i` | Print initial bounds. |
| `-s` | Print generation statistics; requires `APPSTS_STATS=ON`. |
| `-t` | Print CPU time; requires `APPSTS_STATS=ON`. |
| `-e` | Print the canonicity processing count; requires `APPSTS_STATS=ON`. |
| `-p`, `-c`, `-q` | Print partial matrices, complete matrices, and zero rows, respectively; Debug builds only. |
| `-h`, `--help` | Show usage. |

`-C` accepts individual rows, inclusive ranges, and open ranges; for example,
`-C '-2,4,6-'`. The final row is always checked. By default, rows 3 onward and
the final row are checked.

The point count must be between 3 and 64. This is a representation limit,
not a guarantee that large searches will finish quickly. Replication bounds
and the upper block bound must be positive and within the combinatorial
limits. The lower block bound may be zero. Every point must occur in at
least one block.

## Environment variables

Three environment variables control how a search is split, resumed or
estimated. None of them changes which designs exist; they only choose which
part of the search a process runs.

| Variable | Format | Meaning |
| --- | --- | --- |
| `APPSTS_SPLIT` | `row,job,jobs` | Split the search into `jobs` independent processes. |
| `APPSTS_START` | `N` | Resume a split job from unit `N`; requires `APPSTS_SPLIT`. |
| `APPSTS_PROBE` | `seed,probes` | Estimate the size of the search with Knuth's random-probe method instead of searching. |

### Splitting a search: `APPSTS_SPLIT`

At the given zero-based `row`, the canonical partial designs (called *units*)
are numbered 0, 1, 2, … in search order. A process keeps only the units with
`unit % jobs == job` and searches below them exhaustively. Running `job =
0, …, jobs - 1` together covers the whole search exactly once:

```sh
for k in $(seq 0 9); do
  nohup env APPSTS_SPLIT="10,$k,10" ./build/antipasch_psts -b 37 -B 37 -r 6 -R 7 16 \
      > out16_$k.txt 2> units16_$k.txt &
done
```

Each job logs `unit N` to stderr when it starts a unit. Units can differ
enormously in cost, so jobs finish at very different times.

Run long searches from a terminal that will stay open, under `nohup` or in
`tmux`. IDE terminals (such as CLion's) may kill every child process when the
tab closes, even with `disown`.

### Resuming a split job: `APPSTS_START`

`APPSTS_START=N` skips units numbered below `N`; skipping only replays the
cheap search above the split row. To resume an interrupted job, restart it
with the same `APPSTS_SPLIT` and with `N` set to the last `unit N` in its
stderr log:

```sh
nohup env APPSTS_SPLIT="10,3,10" APPSTS_START=2393 ./build/antipasch_psts -b 37 -B 37 -r 6 -R 7 16 \
    > out16r_3.txt 2> units16r_3.txt &
```

The resumed job searches unit `N` again from the beginning, so designs from
that unit can appear in both output files; remove duplicates by block list
when merging. Design numbers restart at 1 in each invocation.

### Estimating a search: `APPSTS_PROBE`

`APPSTS_PROBE="seed,probes"` replaces the exhaustive search with `probes`
random root-to-leaf walks through the same search tree (D. E. Knuth,
"Estimating the efficiency of backtrack programs", *Math. Comp.* **29** (1975)
121–136). At each node it enumerates the accepted children (lexicographic
order, completeness and canonicity, exactly as the search does), picks one
uniformly at random, and multiplies the branching factors along the path.
The averages are unbiased estimates of the number of nodes on each row, the
number of complete designs, and the CPU time of the full search, printed
with standard errors:

```sh
APPSTS_PROBE="1,100000" ./build/antipasch_psts 10
```

Unbiased does not mean reliable. On heavily unbalanced trees, almost every
walk dies early, and the rare deep paths that carry most of the cost are
missed, so the estimate can be far too small with a deceptively small
standard error. For maximal anti-Pasch PSTS(16), for example, 100,000 walks
never passed row 9. Treat a probe estimate as a lower bound unless walks
regularly reach the last row.

## Tests and debug builds

After building, run:

```sh
ctest --test-dir build -C Release --output-on-failure
```

`BUILD_TESTING` defaults to `ON`. C helper tests cover bit operations at all 64
positions, triple-index round trips, mitre fixtures, compact output formatting,
exact labeled counts, and
Lagrange checks (including arithmetic through `64!`). If Python 3 is
available at configuration time, CLI tests also check argument validation,
pair uniqueness, absence of Pasch configurations, automorphism counts, and
mitre counts using independent enumeration, and labeled counts and their sum.
CMake reports when the Python
tests are unavailable.

For a Debug build with assertions, matrix output options, and address/undefined
behavior sanitizers (Clang or GCC):

```sh
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug -DAPPSTS_SANITIZERS=ON
cmake --build build-debug --config Debug --parallel
ctest --test-dir build-debug -C Debug --output-on-failure
```

GitHub Actions is configured to build and test Linux, macOS, and Windows
releases, plus Linux sanitizer and alternate-feature builds.

## CMake options

Pass options at configuration time with `-DNAME=VALUE`.

| Option | Default | Meaning |
| --- | --- | --- |
| `APPSTS_STATS` | `ON` | Collect statistics and enable `-s`, `-t`, and `-e`. |
| `APPSTS_STATIC_LEX` | `ON` | Precompute triple lookup tables; `OFF` calculates indices instead. |
| `APPSTS_SANITIZERS` | `OFF` | Enable address and undefined behavior sanitizers; requires Clang or GCC. |
| `BUILD_TESTING` | `ON` | Build and register the tests. |

To build just the executable without tests, configure with
`-DBUILD_TESTING=OFF`.

## Install and clean

To install the executable into a chosen prefix:

```sh
cmake --install build --config Release --prefix /your/install/path
```

The executable is installed under `bin` in that prefix, and the license under
`share/licenses/APPSTSGenerate`. To remove compiled
outputs while keeping the configuration, run
`cmake --build build --config Release --target clean`. To start from scratch,
remove the build directory and configure again. Generated build directories
and personal IDE settings are excluded by `.gitignore`.

## License

BSD 3-Clause; see [LICENSE](LICENSE).
