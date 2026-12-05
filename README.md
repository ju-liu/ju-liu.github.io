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
