# Wiki pages for the OpenProject project `pep-edit`

These Markdown files are the source of the [PEP-EDIT wiki](https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki).
The OpenProject API cannot write wiki pages (decision Q4 in [../plan.md](../plan.md)), so they are
**pasted by hand**: after editing a file here, copy its whole content into the matching wiki page and
save. Keep the two in sync — edit here first, then re-paste.

| File | Wiki page title | Note |
|---|---|---|
| `Overview.md` | *(start page)* **Wiki** | OpenProject's default start page; paste the Overview content into it |
| `Roadmap.md` | Roadmap | |
| `Changelog.md` | Changelog | |
| `Development.md` | Development | |
| `workstream-3d-embedding-refactor.md` | 3D embedding refactor | |
| `workstream-secondary-structure-constraints.md` | Secondary-structure constraints | |
| `workstream-template-3d-viewer.md` | Template 3D viewer | |
| `workstream-keep-matching-template-atoms.md` | Keep matching template atoms | |
| `workstream-hydrogen-handling.md` | Hydrogen handling | |

Conventions:

- Cross-links between wiki pages use absolute URLs
  (`https://openproject.rpbs.univ-paris-diderot.fr/projects/pep-edit/wiki/<slug>`); the slug is the
  lower-cased, dash-separated page title. If a page is renamed, fix the links on the other pages.
- Code and design details link to GitHub (`https://github.com/nchenche/...`, branch `development`).
- Work packages link as `.../projects/pep-edit/work_packages/<id>`.
- Pages are written for colleagues (English, Q7): short, user-facing, about one screen per
  workstream page. The step-by-step detail stays in the Epics and in `docs/dev/work/` on GitHub.
