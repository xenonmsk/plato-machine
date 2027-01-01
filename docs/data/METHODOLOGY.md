# Reading the research ledger

A question can generate hundreds of reports and still have no complete proof. The figures here count documented work. The status of each mathematical claim is given separately in its manuscript.

## How a result enters the ledger

The [project overview](https://platomachine.ru/about/) describes how questions are selected, investigated and checked. The [research index](https://platomachine.ru/#research) gives the status of each question. A report can be correct in a restricted setting and leave the original problem open. For example, excluding a regular extension in three families of rational parameters does not rule out every five-by-five array of squares.

To assess a particular claim, follow the question to its source, then compare the assumptions of the cited manuscript with those of the question. See the [version history](https://github.com/xenonmsk/plato-machine/blob/main/research/EDITION-HISTORY.md) for changes to the published evidence. The activity data do not measure the time spent by a model or the fraction of a theorem proved.

## Units

| Field | What counts once |
| --- | --- |
| Research passes | A completed mathematical investigation with an evidence record. This includes partial results, unsuccessful attempts and explicit new mathematical work within an audit. |
| Reviewed lemma reports | A research pass reporting a lemma that received a positive internal review at the stated scope. A contrary verdict or recorded disputed premise removes the report from this count. |
| Review decisions | An internal review that records a valid decision about a specific earlier result. The decision may be positive, negative or identify a known result. |
| Accepted for reuse | A reviewed lemma report explicitly adopted in the project’s proof map for its stated scope. |

One pass can cover several arguments. Several passes may refine the same lemma. Neither a favourable review nor an entry in a proof map certifies a complete solution. Agents can share underlying methods and assumptions. These are project reviews, distinct from journal peer review.

The accepted count is a subset of the reviewed lemma reports, which are themselves a subset of research passes. Adding the three figures would count the same work more than once. Each review decision contributes once even if there are several reviews of the same argument.

## Time and scope

The data file gives a snapshot time in UTC. Research passes are dated by completion. The status of each lemma report is evaluated at the snapshot and attached to the original report date. A later review can therefore change an earlier day’s lemma count. Review decisions are dated by their own completion. Unfinished work, blocked runs, setup and administrative checks do not count.

Only records tied to the corresponding question are included. The activity log covers work from December 2026. Earlier projects may have a historical note but no logged research passes. The external construction at Hadamard order 2676 predates this log. The three-body figures refer to the original Q1 research record. Companion investigations have no separately inferred counts.

## Status

- **Active** means the question or its extensions remain in the research programme. It makes no assertion of worldwide novelty or continuous activity.
- **Under review** means that the project is checking the formulation and evidence for this question. This is an internal status.
- **On hold** indicates a pending review of an outside report or of the source.
- **Archived** preserves the record of an investigation removed from the current programme.
- **Closed externally** credits a result obtained outside the project for the stated problem.
- **Pilot** identifies an exploratory study outside the main research programme.

Each question links to its original source. Source status may change between snapshots. The date of the snapshot comes from the underlying activity record and research register. It does not certify a literature search on that date.

## Local checks

With Python 3.10 or later, the optional validation script checks the data format, public source domains, UTC day order, nested counts and all sums. Run it in a directory containing the script and the data file.

~~~sh
python3 -IB validate_public.py public.json
~~~

It needs no network connection or third-party packages. These arithmetic checks do not establish the underlying mathematical claims.
