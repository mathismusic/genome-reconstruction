# v9: guide-assisted resolution of a short-read assembly graph

Written by jill from the code of `scripts/graph_resolve.py`, md5 `5e233125b5ee006ec58e88ecb3672804`, committed
as `296449a` ("v9"). Every number below was read from that file or measured on its outputs today. It was not
taken from memory.

## 1. Which file this describes

This is v9 as frozen. It is v8 (frozen md5 `0661d84c`) plus three changes:

- an output filter that drops a contig already spelled inside a join (commit `6bea8e0`);
- one-sided joins (step 10b);
- a runner-up score redefined as the best score among *other* anchors.

The joins of v8 are unchanged in all 20 benchmark runs. Every v8 join is kept with the identical walk.

Status as I write: Krishna confirmed v9 as final (relayed by jack). Afterwards, the QUAST rerun showed v9 adds 8 misassemblies over v8 (section 8, limit 4). jack has asked Krishna whether to revert to v8. If he does, delete step 10b and the runner-up sentence in step 8; nothing else in this document changes.

## 2. Input and output

The program takes four arguments:

`graph_resolve.py <graph.gfa> <contigs.paths> <guide.fa> <out-prefix>`

- **`graph.gfa`** is SPAdes' assembly graph (`assembly_graph_with_scaffolds.gfa`).
  - From each S line it reads a unitig's sequence and depth: the `DP` tag, or `KC` divided by length.
  - From each L line it reads a link and its overlap (77 bp in all our graphs).
  - It ignores the graph's P lines.
- **`contigs.paths`** is SPAdes' list of contigs as unitig paths. It skips the reverse-complement entries (names ending in `'`). A `;` inside a path marks a gap SPAdes jumped; it is read through.
- **`contigs.fasta`** is read from the same folder as `contigs.paths`. It gives each contig's sequence. Each contig's coverage is read from its name (`NODE_i_length_L_cov_c`).
- **`guide.fa`** is any FASTA of a related genome: a whole genome, or one chromosome. It is used only to decide.
- Two tools are used: minimap2 through its Python binding `mappy` (preset `asm20` for every alignment), and GraphAligner (`-x vg`, 16 threads).

It writes these files:

- **`<prefix>.fasta`:**
  - one sequence per chain of joined anchors (`walk_i`);
  - every other SPAdes contig unchanged, under its own name.

  The one exception is a contig whose whole unitig path a join's walk already spells; it is not written again. The output contains no guide bases and no N, because every base comes from a SPAdes contig or a unitig. A contig that SPAdes itself wrote across a gap is output as SPAdes wrote it. If nothing is joined, the output is SPAdes' contigs.
- **`<prefix>.joins.tsv`** has one line per joined end, so each join appears twice, once from each end. The columns are: the anchor, its orientation, the next anchor, the orientation it is entered in, the window score, the runner-up score, the number of places of the end, and the walk as a unitig path.
- Side files:
  - `<prefix>.anchors.fa`;
  - `<prefix>.stretches.fa` and `<prefix>.stretches.gaf`: the guide stretches and their GraphAligner alignments;
  - `<prefix>.windows.fa`: the fallback windows.

## 3. Terms

**Genome and reads.** A genome is a long string over A, C, G and T. Sequencing gives short pieces of it, 150 bases long here, called reads. Many parts of a genome occur in several near-identical copies, called repeats.

**Unitig and assembly graph.** An assembler joins overlapping reads into an assembly graph. Each node is a unitig: a stretch of sequence the reads determine unambiguously. A unitig can be read forward (+) or as its reverse complement (−). A link says that one oriented unitig can be followed by another, sharing a fixed overlap (77 bp here). Where a repeat occurs several times, the copies collapse into one unitig with several links in and out. That fork is a branch point.

**Depth.** A unitig's depth is how many reads cover it, on average. A unitig present once in the genome has the typical depth. A collapsed repeat has a multiple of it.

**Contig.** SPAdes uses read pairs to resolve some branch points itself. A contig is one walk through the graph that SPAdes is sure of, so its sequence is a chain of unitigs. Contigs stop where SPAdes could not decide.

**Single-copy unitig.** A unitig at least 1,000 bp long whose depth is below 1.5 times the typical depth. The typical depth is the median depth of unitigs at least 10 kb long.

**Anchor.** A contig at least 1,000 bp long whose coverage is below 1.5 times the median coverage of contigs at least 10 kb long. Anchors are taken to occur once in the genome. Every decision v9 makes is about what follows an anchor.

**End.** An anchor has two ends. The end written (A, +) means leaving anchor A at its right end, reading A forward. The end (A, −) means leaving A at its left end, reading A's reverse complement. An end's last unitig is the unitig of A's path at that side. The anchor's first unitig, as entered, is its start unitig.

**Interior.** For a walk from one anchor to the next, the interior is the number of bases strictly between the two anchors. It is the sum, over the unitigs between them, of the unitig's length minus its overlap, minus the overlap into the next anchor.

**Place.** A place of an end is a spot in the guide where the end's last 1,000 bp align with at least 200 bp aligned. A place has a guide sequence, a guide coordinate for the end, and a direction (+1 or −1). The direction is the way the guide runs when one walks out of the anchor.

**Guide stretch.** For each place, the guide sequence from the start of that alignment through 20,000 bp beyond its far edge, oriented in the walking direction. It holds what the guide says comes after the end.

**Guide walk.** The path GraphAligner finds for a guide stretch through the assembly graph, read from the end's last unitig onward until it enters the next anchor.

**Window and branch point.** A walk's window is the last 1,000 bp of the anchor, then the walk's interior sequence, then the first 1,000 bp of the next anchor after the overlap. The branch point is the window's first base after the anchor.

**Score.** A window's score is the number of matching bases in its best qualifying alignment to the guide stretch (step 6). It is 0 if no alignment qualifies.

**Runner-up.** The best score among the end's candidates that lead to a different anchor. It is 0 if there are none.

**Fallback.** The decision used for an end none of whose guide walks reaches an anchor. It enumerates walks through the graph instead (step 8).

**Length-matched route.** In the fallback, the walk to an anchor whose interior is closest to the guide's distance between the two facing places.

**Mutual join.** Two ends that chose each other are joined.

**One-sided join.** An end's choice is joined even though the chosen end made no choice (step 10b).

**Chain.** Anchors linked by joins, output as one sequence.

## 4. The algorithm, in the order the code runs

**Step 1. Read the graph.** Read unitigs, depths and links. Each link is stored in both directions, so the graph can be walked from either strand. No constant.

**Step 2. Single-copy unitigs.**
- Rule: typical depth = the median depth of unitigs ≥ 10,000 bp (or of unitigs ≥ 1,000 bp if there are none that long). A unitig is single-copy if it is ≥ 1,000 bp and its depth is < 1.5 × typical.
- Why: a walk must stop when it reaches sequence that occurs once, because that sequence belongs to the next anchor. Repeat unitigs must not stop it.

**Step 3. Anchors.**
- Rule: typical coverage = the median coverage of contigs ≥ 10,000 bp (or ≥ 1,000 bp). A contig is an anchor if it is ≥ 1,000 bp and its coverage is < 1.5 × typical.
- For each anchor the code records each end's last unitig and the anchor's start unitig in both orientations. It also records the set of unitigs on each anchor's path.
- Why: a decision means "this unique piece is followed by that unique piece". A contig at high coverage is a collapsed repeat and could sit in several places.

**Step 4. Places.**
- Rule: for each end, the anchor's last 1,000 bp on that side are aligned to the guide on their own. Every alignment mappy reports with ≥ 200 bp aligned is a place.
- The end's guide coordinate is the alignment's edge on the end's side (`r_en` or `r_st`). The direction comes from the end's side and the alignment's strand. The guide stretch is the aligned part plus 20,000 bp onward.
- An end with no place decides nothing.
- Why align the end alone and not the whole anchor: if the end also occurs elsewhere, the anchor's full-length alignment would hide that second copy.
- The coordinate is not corrected for end-side bases the alignment leaves unaligned. Section 7, question 1 gives the measurement.

**Step 5. Guide walks.**
- Rule: every guide stretch is aligned to the assembly graph with GraphAligner. An alignment counts only if it starts within the first 200 bp of the stretch, because later parts of the stretch align elsewhere. Its path is oriented so that it contains the end's last unitig, and read onward from there.
- Along the way the code remembers the last anchor start unitig the path passed. It stops at the first single-copy unitig.
- The walk is kept only if three things hold:
  - an anchor start was passed;
  - that anchor is not the end's own anchor;
  - the single-copy unitig is part of that anchor's path.
- The walk is the path up to that anchor's start unitig. Each kept walk is a pick: (score, anchor end entered, walk).
- Why: repeat unitigs, including other anchors' end unitigs, never stop the path. So the guide chooses the route through a repeat, not the length of the walk. The membership check confirms the path really entered the anchor it names.

**Step 6. Window score.**
- Rule: spell the window (anchor's last 1,000 bp, interior, next anchor's first 1,000 bp after the overlap). Align it to the guide stretch of the place that produced the walk. An alignment qualifies if three things hold:
  - it is on the stretch's strand;
  - it starts at or before the branch point;
  - it ends at least 200 bp into the next anchor's flank.
- The score is the largest number of matching bases among qualifying alignments, or 0.
- Why: matching bases reward guide sequence that runs across the branch point into the next anchor. The 200 bp rule stops a window that matches only the first anchor from scoring.
- The alignment need not begin at the anchor's end, because the place already fixes where the end is. So guide-only sequence between the end and the branch point (a deletion in the assembled genome) does not stop it. This was v7's change, decided by Krishna on the development cases.

**Step 7. Guide-walk decision.**
- Rule: an end's picks are sorted by score, highest first. The end is decided for the top pick if:
  - it has only one pick, or
  - the top score is strictly higher than the second, or
  - the top two picks enter the same anchor end.
- A pick with score 0 counts. According to the docstring, on the six development cases this did better than ignoring such walks or sending the end to the fallback. A score-0 walk is mostly a path that enters the next anchor by only a few bases.
- If the top two picks tie and enter different anchors, the end is undecided. It does not go to the fallback.

**Step 8. Runner-up (v9).** For a decided end, the runner-up is the best score among its picks that enter a different anchor, or 0. v8 stored the second pick's score instead, even when that pick entered the same anchor. The decision rule in step 7 is identical in both. v8's joins never read this value; only step 10b does.

**Step 9. Fallback, for ends with no pick at all.**
- **Candidates.** From the end's last unitig, a shortest-path search finds every anchor whose start unitig is reachable within 20,000 bp of interior. The search orders walks by interior length. It never enters a single-copy unitig and stops at any anchor start. For each anchor reached it keeps the shortest walk. The search does not exclude the end's own anchor. A walk can reach that anchor's start unitig in either orientation: around a circle into its start, or turning back into the same end. Such a walk is a scored candidate and can be the end's choice or its runner-up. Steps 5 and 10b exclude the own anchor; this step does not.

  Measured over all 20 runs, by replaying the fallback from each run's saved GraphAligner output (`bench/final/diag_own_anchor.py`; every replay reproduces v9's joins byte for byte):
  - The own anchor is a candidate at 269 of 690 fallback ends.
  - It is the decided choice at 5 ends, each time as the only candidate. Three are chr11 NODE_11's right end, with chimp, orangutan and the true genome; earlier measurement showed that contig is chimeric. None of the 5 became a join. No output contains a join from an anchor to itself.
  - It never ties for the top score, so it never blocks a decision.
  - It is the runner-up of a decided end 7 times, and scores above 0 in 3 of them, all NODE_11's left end on chr11. With chimp and orangutan that end has a mutual join, which ignores the runner-up. With the true genome the end is decided but unjoined, and this runner-up rules out a one-sided join there.
- **Length-matched route.** If the end has exactly one place, the code looks at each anchor reached. If that anchor's facing end also has exactly one place, and three more things hold, it adds the walk whose interior is closest to the distance d between the two places:
  - both places are on the same guide sequence;
  - they face each other (opposite directions);
  - −1,000 ≤ d ≤ 20,000.

  That walk is found from the set of all interior lengths reachable at each unitig, kept as a bitset. It is added only if it differs from the shortest walk.
- Why the length-matched walk: the shortest walk can cut through a repeat whose body the guide spans. No length cutoff is used, because the assembled genome may have lost sequence the guide has.
- Why exactly one place on each side: an end with several places sits in a repeat family. Some unrelated anchor then faces one of its places by chance. A walk of about any length can be found through the repeat's tangle, so the distance would not be evidence.
- **Decision.** Every candidate walk is scored as in step 6 against every place of the end, keeping the best. An anchor's score is that of its best walk. The end is decided for the best anchor only if its score is above 0 and strictly above every other anchor's. An end with no place scores 0 everywhere, so it stays undecided.

**Step 10. Joins.**
- **10a. Mutual.** End e chose anchor B, entered in some orientation. The end of B that faces e is B's end on the entering side. If that end chose e's anchor, entered so that it faces e, the two are joined. Each end keeps its own walk. B may be e's own anchor. That is what closes a circular genome covered by one anchor. An end whose fallback walk turns back into the same end also passes this test, with itself as the facing end.
- **10b. One-sided (v9 only).** e's choice is also joined if all of the following hold:
  - the facing end of B chose nothing;
  - no end other than e chose it;
  - B is not e's own anchor;
  - e's score is above 0;
  - e's runner-up is 0.

  The facing end then gets e's walk, read backwards.

  Why: with no second end to agree, the one choice must be backed by guide sequence across the branch point and must be unopposed.

  One-sided joins cannot conflict with each other or with mutual joins. Each needs an undecided target end that only one end chose, and a decided end is never such a target.

**Step 11. Output.**
- Chains are read starting at each anchor end whose other end is not joined, in name order. Each chain follows joins until the next anchor is already used. Anchors left over have both ends joined; they form circles, which are output once, starting from the alphabetically first anchor.
- A chain is spelled from the anchors' contig sequences and the walks' unitigs, with overlaps removed.
- Then the duplicate filter runs. A contig, anchor or not, whose whole unitig path (in either direction) lies inside some join's walk is not output on its own. Every other contig is output unchanged.

## 5. Every tie-break and every no-decision case

No decision:

- An end with no place: no guide walk, and every fallback score is 0.
- A guide alignment starting 200 bp or more into the stretch is ignored.
- A guide path that does not contain the end's last unitig is ignored.
- A guide path is ignored if it reaches a single-copy unitig with no anchor start before it, if the last start passed is the end's own anchor's, or if the unitig is not in the last-passed anchor.
- Guide walks: the top two picks tie and enter different anchors. The end is undecided and is not sent to the fallback.
- Fallback: the best anchor scores 0, or two anchors tie for best.
- Join: two ends chose each other's anchors but not each other's facing ends. That is no mutual join, and step 10b needs the target end undecided.

Tie-breaks:

- Guide walks, three-way ties. Only the top two picks are compared. With scores A = 10, A = 10, B = 10, the end is decided for A, as long as the two A picks sort first. Picks with equal scores keep the order of GraphAligner's output lines, because Python's sort is stable. Among equal picks to the same anchor, the first in that order supplies the walk.
- Fallback, two walks to the same anchor with equal score. The length-matched walk wins: the code takes the maximum over (score, index), and that walk is appended second.
- Length-matched route, choice of length:
  - the reachable interior closest to d;
  - on equal distance, the shorter one;
  - then the lower predecessor name.
- Length-matched route, choice of walk. Among walks with the chosen length, the walk is rebuilt backwards, taking at each step the first predecessor in name order that keeps the length reachable. Other walks of the same length are not tried.
- Shortest walk: among equal interior lengths, the search's heap order, which compares paths by name.
- Two anchors with the same start unitig: the anchor later in name order owns it, because anchors are processed in sorted order. I have not measured how often this happens.
- Output walk of a mutual join. The two ends may have chosen different walks. The output spells the walk of the end the chain leaves from, which depends on anchor names.

## 6. Worked example: the Syn3B junction NODE_1 / NODE_2

The data:
- Truth: the JCVI-syn3A genome.
- Reads: real Illumina, subsampled to 50x.
- Guide: JCVI-syn1.0 (CP002027.1).

SPAdes gives 38 unitigs, every link with a 77 bp overlap, and 27 contigs. The typical unitig depth is 22.31, which leaves 5 single-copy unitigs. The typical contig coverage is 22.18.

Only two contigs are anchors: NODE_1 (283,008 bp) and NODE_2 (251,953 bp, a single unitig, 63345). NODE_3 (1,592 bp) and NODE_4 (1,508 bp) are long enough but sit at 1.9 and 1.8 times the typical depth, so they are repeats. The genome is a circle, so there are two junctions. This example follows the one between NODE_1's right end and NODE_2's right end.

**Places.**
- The end (NODE_1, +) aligns to the guide in two pieces, both on the reverse strand.
  - Query bases 418–1,000 align to guide 97,022–97,604 and reach the contig's end.
  - Query bases 0–420 align to guide 104,574–104,994.

  Both pieces are places, so this end has two. The 6,970 guide bases between the pieces are missing from the assembled genome, which is a reduced form of syn1.0.

  Walking out of NODE_1's right end runs down the guide. The first place puts the end at 97,022 with direction −1.
- The end (NODE_2, +) aligns in one piece, forward, to guide 91,231–92,231 with 1,000 matching bases. Its end is at 92,231 with direction +1.
- The two places face each other on the same guide sequence, 4,791 bp apart: (92,231 − 97,022) × (−1).

**Guide walk.**
- GraphAligner aligns the stretch from NODE_1's place to the graph. From NODE_1's last unitig (58612−), the path runs through 13 repeat unitigs: 62710−, 62708−, 62624−, 62780+, 57348−, 41640+, 37499−, 96429−, 55503−, 45760+, 63181−, 94441+ and 62350+. They are 98–1,592 bp long, at 0.8–2.5 times the typical depth.
- The path then enters unitig 63345 in reverse. 63345 is NODE_2's start unitig in that orientation and is also single-copy, so the walk stops there and names the end (NODE_2, −).
- Interior = Σ(length − 77) over the 13 unitigs, minus 77 = 4,791 bp. That equals the guide's distance between the places.

**Score.**
- The window is NODE_1's last 1,000 bp, then 4,868 bp of walk sequence, then NODE_2's first 1,000 bp after the overlap: 6,868 bp in all.
- Aligned to the stretch, its best qualifying alignment has 6,450 matching bases. Recomputed from both of NODE_1's places, it is 6,450 each time.
- No guide walk from this end reaches another anchor, so the runner-up is 0. The end is decided: (NODE_1, +) → NODE_2 entered as −.

**The other side.** NODE_2's right end, (NODE_2, +), has its own guide walk. It reaches NODE_1, entered as −, with score 6,373 and runner-up 0.

**Join.** Each end chose the other's anchor, entered so that it faces back. This is a mutual join.

**Check against the truth.** The partner is right. One guide alignment covers ≥ 200 bp of both anchors (evidence "spanning"). The filled stretch matches the truth: length error 0, identity of the filled interior 1.0.

**The second junction** (NODE_1's left end with NODE_2's left end) shows three other parts of the method:
- (NODE_1, −) had no guide pick, so it went to the fallback: three candidate windows, one of them a length-matched route. It decided with score 6,064.
- (NODE_2, −) was decided by a guide walk with score 0.
- The two ends chose walks that differ at two unitigs (41640+ against 56051−, 45760+ against 49618+), with the same interior of 4,790 bp. Both fill correctly.

**Output.** All four ends are joined, so the two anchors form a circle. It is output as one sequence. 13 of the 25 other contigs lie inside the two walks and are not repeated. 12 are written unchanged.

## 7. What was fixed before the held-out data, and what was chosen after seeing it

**Fixed before held-out.** Everything in v8 was fixed before any held-out result was seen: steps 1–7, step 9 and the mutual join 10a. v8 was frozen by md5 `0661d84c` (log block jack-v8frozen). It was chosen by a rule written down beforehand (block jack-prereg2) that compared candidates only on development cases:
- Syn3B and JKD6159;
- the human chr6 window with rat, orangutan and chimp;
- fly window 1 with *D. simulans* and *D. yakuba*;
- the true-genome guides.

The held-out cases are human chr2, a second human window drawn with seed 467 (chr11), and fly window 2. Their windows were drawn by procedures fixed in the same blocks. No held-out output was opened until v8 was frozen.

Two earlier choices were made on development cases only:
- score-0 guide walks count;
- the window alignment need not start at the anchor's end (v7).

**Chosen after seeing all cases:**

- *The duplicate-output filter.* It changes only what is written, not any decision. On all 39 v8 and GraphAligner runs, joins were byte-identical before and after.
- *The one-sided join (10b), and with it the runner-up of step 8.* jack's account of what he saw:
  1. He first ran v4's rule (the chosen end made no choice and no other end chose it) on all 20 runs, held-out ones included.
  2. He read each of its 5 wrong joins: fly window 2 NODE_5→NODE_20 with both fly guides, chr6 orangutan, chr6 chimp and chr11 orangutan.
  3. He then added "score above 0" and "runner-up 0" to remove them.

  What he saw were per-join partner verdicts and fill-ok counts on every case. No threshold was tuned: any rival margin from 1.2 to 5 times gives the same joins. But the conditions were chosen on these results. So v9's rows for chr2, chr11 and fly window 2 are not a held-out test. v8's are.

## 8. Known limits, with measured numbers

Numbers are for real guides unless stated. Limits 1, 2 and 8 count only the ape and fly runs. Limits 4, 5 and 7 also include the two bacteria (Syn3B with syn1.0, JKD6159 with *S. aureus* AP024738), which add 5 joins.

1. **Breaks the guide backs but v9 does not join.**
   - Take the breaks the graph can resolve: v8's right joins with the true genome as guide, 298 across the 10 ape and fly runs. Of those, the real guide backs 208, meaning one guide alignment covers both anchors, or each end has exactly one place, facing the other.
   - v9 joins 126 of the 208 (v8: 107). That is 98 of 147 on human and 28 of 61 on fly.
   - Why the rest are missed has not been measured end by end.
2. **Breaks no real guide backs:** 90 of the 298. No guide-based decision can resolve these.
3. **Far guide.** Rat backs 0 of 37 breaks on chr6 and 0 of 32 on chr2, and v9 makes no joins with rat.
4. **Wrong-length fills.** Of 135 right-partner joins:
   - 94 fill ok, 12 local (an error of 200–999 bp), 5 relocation (1 kb or more), 24 broken;
   - the 21 one-sided joins have 20 right partners but only 8 ok fills;
   - against v8, QUAST counts 8 more misassemblies and 2 more local misassemblies: fly window 2 *D. simulans* 3 → 6, *D. yakuba* 1 → 3, fly window 1 *D. simulans* 6 → 8, chr11 orangutan 3 → 4.
5. **Wrong partners:** 4 of 139 joins.
   - chr2 orangutan NODE_22→NODE_6: a route through a paralog.
   - chr11 NODE_11−→NODE_18−, with both chimp and orangutan. The join's window aligns in one piece to both apes. In the truth it splits into two pieces, at 4.354 Mb and 3.468 Mb, so the inference is a human-specific rearrangement.
   - chr11 orangutan NODE_26→NODE_22: a one-sided join.
6. **Why wrong lengths happen** (measured on v8's 29 wrong-length fills). Searching v8's own route search for a walk of the true length:
   - in 2 the guide knew the length and v8 picked another walk;
   - in 9 a right walk exists but the guide's gap is wrong or unknown;
   - in 9 the walk of about the true length that v8's search returns does not match the truth;
   - in 9 there is no walk within 200 bp of the true length in the search.
7. **The two ends of a join can choose different walks:** 52 of 139 joins. The output spells the walk of the end the chain leaves from.
8. **Place coordinates stop short of the end** (section 9, question 1). On fly window 2 with *D. simulans*, 40 of 49 single-place ends have alignments that stop short of the contig's end. The median shortfall is 77 bp, 6 of the 49 fall short by 200 bp or more, and the maximum is 634.
9. **Coverage too low for the graph.** On JKD6159 at 50x, 538 of 984 unitig sides have no link at all. That case is outside what graph-level resolution can do.

## 9. Answers to joey's five questions from the code

**1. End coordinate taken at the alignment's edge.**

Correct. The coordinate is `r_en` or `r_st`, with no correction for the unaligned end-side bases. That shortfall is 1,000 − `q_en` for a + end and `q_st` for a − end. No correction was ever designed; it is a property of the code, not a stated choice.

Measured today (`bench/final/diag_place_shortfall.py`), over ends with exactly one place, the only ones whose coordinate feeds a length-matched route:

| case | ends | stop short | median shortfall | ≥ 200 bp | max |
|---|---|---|---|---|---|
| fly window 2, *D. simulans* | 49 | 40 | 77 bp | 6 | 634 |
| fly window 1, *D. simulans* | 38 | 30 | 76.5 bp | 2 | 351 |
| chr11, orangutan | 38 | 29 | 36.5 bp | 3 | 394 |
| chr2, chimp | 63 | 19 | 0 | 1 | 324 |

Pulling both coordinates inward makes the wanted interior too long by the sum of the two shortfalls. For a typical pair of fly ends that is about 150 bp, below the 200 bp tolerance for a correct fill. How often it changes which walk is chosen has not been measured. The same coordinates feed the scorer's "places_only" evidence and the guide gap in the route test.

**2. A = 10, A = 10, B = 10.**

Yes, the end is decided for A. The clause "the top two enter the same anchor" exists for an end whose two best walks reach the same anchor; this three-way tie is a corner of it. Which picks come first among equal scores is GraphAligner's output order. Reruns reproduced every join byte for byte (39 runs, then 20), so this order changed no outcome in our runs. How often the corner occurs has not been counted. The paper should state the rule as coded, or call it a tie corner.

**3. "No rival" in the one-sided rule.**

The code's meaning: no other anchor among the end's own candidates scores above zero.
- For an end decided by guide walks, the candidates are the anchors its guide walks reach. Anchors it reaches only through the graph are never scored.
- For a fallback end, the candidates are the anchors the graph search reaches.

The docstring's "no other anchor the end reaches" is exact only for fallback ends. The paper should state the two cases. The docstring could be corrected, a comment-only change, if Krishna wants.

**4. Shortest against length-matched walk, equal score.**

Yes, the length-matched walk wins. It is appended second, and the code takes the maximum over (score, index). I know of no record that this was chosen on purpose. It fits the reason that walk exists: it carries the guide's distance as extra evidence. Worth stating in one clause.

**5. An end with a tied guide-walk pick never reaches the fallback.**

Yes, and the docstring says so: the fallback is for ends where no guide path reaches an anchor. A guide that points equally to two anchors is treated as ambiguous, not as absent. How many ends stop this way has not been counted.
