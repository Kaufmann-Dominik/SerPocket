# Per-target preparation overrides

Optional `<TARGET>.yaml` (e.g. `MASP2.yaml`) next to this file. Absent = the generic `../default.yaml` applies unchanged.
Every applied override is logged and written to the frozen run config. Example (Phase 3):

```yaml
overrides:
  ligand: ABC                 # het residue name of the primary ligand (default: selection manifest, else largest unknown het)
  keep_hets: [CA]             # kept although farther than cleaning.cofactor_radius or classified as adjuvant
  remove_hets: [XYZ]          # removed although unknown/cofactor
  remove_chains: [A]          # author chain ids of the input mmCIF, removed (disulfides cut by this are logged)
  cap_termini: false          # disable ACE/NMA capping for this target
  justification: "why"        # mandatory when any override is set
```
Protonation of catalytic residues is only reported, never forced (user decision 2026-11-03).
