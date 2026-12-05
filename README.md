# ju-liu.github.io
Source code and content of my personal academic website:

https://ju-liu.github.io

Maintained by Ju Liu.

## Research group members

Edit `_data/members.yml` to update the About page. Entries appear in file order
within the current-member and alumni sections.

- `status`: `current` or `alumni`.
- `name` and `role`: the member's name and position or degree program.
- `co_advisor`, `education`, and `period`: optional details shown in parentheses.
- `description`: optional research interests, responsibilities, or next position.

For example:

```yaml
- status: current
  name: "Family name, Given name"
  role: PhD student in MAE
  education: MS@SUSTech
  period: Fall 2026 - present
  description: Solid mechanics.
```

To record a graduation, set `status` to `alumni`, update the period and description,
and remove any optional details you no longer want displayed. If a graduate
continues in a new degree program, keep separate entries for the completed and
current programs.

## Publications

Edit `_data/publications.yml` to add or update items on the Publications page.
The page groups entries by `type` and keeps their file order within each section;
`year` does not control sorting.

1. Copy an existing entry of the same type and insert it above older entries of
   that type. Use `journal` for journal articles, `chapter` for book chapters,
   `patent` for patents, `misc` for miscellaneous items, or `dissertation` for a
   dissertation.
2. Replace the authors, title, year, publication details, and links. Keep authors
   in the published order. Do not duplicate an existing item or DOI.
3. Save the YAML file. The Publications page uses the shared template
   automatically; no change to `publications/index.html` is needed.

For a journal article, follow this existing entry and replace its values:

```yaml
- type: journal
  authors:
    - name: Y. Sun
      trainee: true
    - name: C. Ding
      trainee: true
    - name: J. Liu
      is_self: true
      corresponding: true
  title: >-
    Half-explicit Runge-Kutta integrators for variational multiscale turbulence
    modeling: Toward higher-order accuracy in space and time
  year: 2026
  journal: Computer Methods in Applied Mechanics and Engineering
  volume: '456'
  pages: '118930'
  doi: 10.1016/j.cma.2026.118930
  preprint: https://arxiv.org/abs/2512.06626
```

- Author flags are optional: `is_self: true` makes your name bold,
  `trainee: true` underlines a group trainee, and `corresponding: true` adds `*`.
  Omit flags that do not apply.
- For journal articles, fill in `journal`, `volume`, `pages` (a page range or
  article number), and `year`. Add `issue` if needed. Quote `volume`, `issue`,
  and `pages` to keep them as text.
- `doi` contains only the identifier, without `https://doi.org/`. The DOI link
  is generated automatically. `doi_url` optionally overrides its destination.
- `preprint` is an optional full URL. Omit unavailable links rather than leaving
  empty placeholders. Additional links use `links`, a list of entries with
  `label`, `url`, and an optional hover `title`.
- For entries without a journal, use `details` for the publisher, patent number,
  institution, or other citation details. The template places `year` after
  `details`; `period_after_year: true` adds a final period. Copy an existing entry
  of the same type to follow its punctuation.

To also feature an article on a research topic page, add its exact DOI to the
`related_publications` list in that page's YAML front matter under `research/`.
The shared entry supplies the citation, so it does not need to be copied there.

Use spaces rather than tabs for indentation. Quote titles containing `: ` or
use `>-` as above for a long title. After pushing the changes to GitHub, check
that the Pages deployment succeeds and the citation and links display correctly.
