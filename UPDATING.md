# Updating Plato machine

The website is a set of static pages built from reviewed public inputs. No server credentials are needed. Use a checkout of this repository only. The default branch is the publication channel.

## Editorial protocol

1. Start from current main. Check relevant new literature, attribution, statement versions, licences, conflicts and unresolved objections. Separate an external result from this project's contribution. Leave an archived problem at its stable URL.
2. The index uses [dated research data](docs/data/public.json). Submit a complete validated snapshot, with UTC dates, defined units and consistent totals. Each question, paper and tool has its own evidence. Q2–Q7 do not inherit the activity totals for Q1. Never project active sessions, notes, raw logs, credentials or speculative results onto this page.
3. Edit the [questions](docs/data/questions.json) and [timeline](docs/data/timeline.json) only when the scientific record changes. Use precise sources. For a retraction, remove the current claim, leave an explicit dated correction and a superseded or withdrawn status, and retain the citation history. Do not restore a withdrawn result via a stale data refresh.
4. Increase the integer revision in [version.json](docs/data/version.json) for every website update. Never reduce the data date. Regenerate the pages locally with Python 3.11 or later. Check rendered pages and changed links, the statement, remaining assumptions and evidence. An update to a manuscript must preserve its earlier versions in Git and include the corresponding reproducible files and updated hashes.

~~~sh
python3 -IB docs/data/validate_public.py docs/data/public.json
python3 -IB build.py
python3 -IB verify_site.py
git diff --stat
python3 -m http.server --bind 127.0.0.1 --directory docs 8080
~~~

Review the exact file list. Review the English, Russian and Simplified Chinese mirrors for scope. Update the exact phrase keys in locales when the English text changes. Retain original-language manuscripts and source references. Commit the inputs, generated pages and manifest together. Never commit a draft, even on a temporary public branch. New scientific claims require a separate publication decision. Do not change code or permissions to resolve a data mismatch.

## Publish verified improvements continuously

A materially stronger, independently checked result in the scope of an existing manuscript triggers a new release. Compare the exact theorem, hypotheses, conclusion and affected cases; a conditional or incomparable result must be labeled separately, not called a stronger unrestricted proof. Rigorous checked manuscripts may be released before full proof-assistant formalization, with the checking level stated. Preserve earlier files, dates, links and scope; create a dated supplement or revision, with a precise comparison and reproducible evidence. Update all language editions and the corresponding problem page. A new public paper must not expose internal review logs or private repository material. Internal checks do not imply external peer review or priority. Publish the exact ready set, verify Git and live manifest, and do not republish a duplicate. See the existing editorial protocol.

## Stable links and reproducible builds

Link to page paths, for example [the atlas](https://platomachine.ru/atlas/?orbit=s1367_5_2_1). A selected orbit and a catalogue anchor can travel together. Do not put a release number in a link. Cite a specific revision of a scientific document with a Git permalink.

Edit only the unnumbered browser sources. The builder writes content hashes into filenames, records them in the asset index, and keeps the preceding generation available for open tabs. Rebuilding the same inputs twice must produce the same manifest. Review newly created files as well as the diff. The offline check follows local references, fragments, orbit names, language mirrors, byte budgets and digests. It does not establish that an external website still works or that a proof is sound.

For a routine statistics update the only edited inputs are the snapshot and its revision. Stage the generated pages, asset index and manifest with them. Verify the public base again before a fast-forward push. If it moved, rebuild from the new base. Never publish a partial set of rebuilt pages or overwrite a later decision.

## Delivery

The static reader checks the public manifest on site visits at most once per five minutes. It downloads changed assets and compares their SHA-256 digests before replacing the current snapshot. A failed integrity check leaves the preceding snapshot in place. No uploaded scripts run on the web server. Verify the publication by comparing the web and repository manifests and looking at the changed page. A Git commit alone does not prove that the website has updated.

Submit corrections as [issues](https://github.com/xenonmsk/plato-machine/issues). Give a public URL, the passage or data row, and the smallest test or calculation demonstrating the issue.

## Evidence and dates

Use one ID per result across languages in [sources.json](docs/data/sources.json). Cite the original question and distinguish a contemporary claim from independent verification. A working paper can be useful evidence even before formal verification. Link a version of the theorem that actually supports the stated scope. Keep the public activity feed separate from edited prose.

The first dated version in this public Git history is the basis of [editions.json](docs/data/editions.json). Check the exact file at that commit before adding an entry. It records neither the date of discovery nor a priority ruling. On a substantive revision, keep that link and date and cite the revision separately. Never date an external theorem by when we added a note about it. Review the three rendered editions. The editorial dictionary is applied last, using the original text as its key.

## Keeping accounts of the same result consistent

The concise answer on a question page comes from that entry’s `result` in [public.json](docs/data/public.json). Link it to the relevant manuscripts in [reading.json](docs/data/reading.json). Give the precise assumptions, method and remaining question in the corresponding record in [insights.json](docs/data/insights.json). Keep its ID and date aligned with [sources.json](docs/data/sources.json). A numerical example and a result that holds uniformly have different scopes.

A new manuscript belongs to one section in [subjects.json](docs/data/subjects.json). Its stable key is its path under `research/` without the extension. Record the first public commit and PDF digest, and the current PDF digest, in [editions.json](docs/data/editions.json). For a revision, keep the first version and pin the new one. A copy on an external platform is current only after a public download matches the new bytes. Retain evidence for earlier versions in the edition history. An AI Track listing is distinct from arXiv submission and peer review.

An update to the activity counts preserves the scientific text. A change of status requires its own evidence. Here “active” means included in the research programme. It carries no claim about who solved a problem, whether a computation is running, or the date of the latest external source check. The date of the data snapshot is reported separately.

Check all language mirrors. A build with missing translations stops before publication. As a final check, run the build twice and compare the two copies of `docs/MANIFEST.json` byte for byte. In the published edition the manifest must match on both the main site and the GitHub Pages mirror.

## Dates, attribution and priority

Each record in [sources.json](docs/data/sources.json) describes one scoped result, external contribution or illustration. A project result must point to the exact lines of a public statement. The date identifies that public version. No part of the activity log, the delivery time of an archive, or the presence of a formal companion establishes priority. Do not infer the status of an entire problem from a partial theorem.

The routine update cannot assert priority. A proposed priority statement requires a separate editorial change with a dated search record, permanent links to the earliest located versions, explicit comparison of assumptions and conclusions, and independent review of that comparison. State the limits of the search. When evidence changes, correct the attribution and preserve the older version.
