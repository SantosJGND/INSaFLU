# TELEVIR Database-Dependent Software Registration

**Scope**: How a TELEVIR (`pathogen_identification`) software that depends on an
external database is defined, seeded into Django, registered in the utility DB,
and consumed at runtime. Uses `settings/default_parameters.py::get_centrifuge_default`
as the reference example.

**Last verified against branch**: `ubuntu-develop` (2026-12-29).

---

## 1. End-to-end flow

1. **Seed triggers** instantiate `DefaultSoftware` and call
   `test_all_defaults_pathogen_identification(user)`
   (`settings/default_software.py`). The settings views call
   `test_all_defaults_once(user)`; tests call the pathogen-identification method
   directly.
2. **Default parameter builders** in `settings/default_parameters.py` create an
   unsaved `Software` plus ordered `Parameter` rows, including a `--db`
   parameter whose default value comes from the utility DB cache.
3. **Dependency gate** `test_default_db()` calls `assess_db_dependency_met()`.
   For `type_of_use == Software.TYPE_OF_USE_televir_global` and a pipeline step
   listed in `PIPELINE_STEPS_DB_DEPENDENT`, it calls
   `Utility_Pipeline_Manager.check_software_db_available()`. If the dependency
   is not met, the software/parameters are not persisted.
4. **Persistence** goes through `test_default_persist_general()` /
   `test_default_persist_specific()` and `DefaultParameters.persist_parameters()`
   into Django `Software` and `Parameter` tables.
5. **Utility DB rows** for available databases are stored separately in
   `utility_local.db` (`database` table), either by pre-existing install data or
   by new builder/registry commands (`build_centrifuge_db`,
   `build_kraken2_db`). The Django settings cache reads these rows to choose
   default `--db` values and UI options.
6. **Runtime** reads the persisted `Parameter` rows, resolves the `--db` value
   into a path (`SoftwareDetail.extract_db` / `excise_db_from_args`), and passes
   it to the classifier command.

---

## 2. File-by-file map

### Constants and models

- `constants/software_names.py`
  - Binary path, `*_name`, `*_name_extended`, `*_VERSION`, default CLI args.
  - `DICT_SOFTWARE_RELATION`: software available per technology
    (`Illumina/IonTorrent`, `ONT`).
  - `polyvalent_software` + `polyvalent_software_pipelines`: required when the
    same software runs in multiple pipeline steps (e.g. Centrifuge runs in
    `viral_enrichment` and `read_classification`).
  - Getters (`get_centrifuge`, `get_centrifuge_name`, ...).
- `constants/constants.py`
  - `Televir_Metadata_Constants.BINARIES["software"]` maps lowercase software
    key (e.g. `centrifuge`) to its environment directory; used by
    `Utility_Pipeline_Manager.check_software_is_installed()` and runtime binary
    resolution (`get_software_binary` / `get_software_bin_directory`).
- `constants/televir_directories.py`
  - Directory roots per setup; Docker/dev resolves to `/opt/televir/...`.
  - `docker_app_directory` holds `utility_local.db`.
- `settings/constants_settings.py`
  - Pipeline step names, technology names, pipeline groupings.
- `pathogen_identification/constants_settings.py`
  - `PIPELINE_STEPS_DB_DEPENDENT`: viral enrichment, host depletion, read
    classification, contig classification.
- `settings/models.py`
  - `Software` (`:113`): name, extended name, version, type_of_use, technology,
    pipeline_step, owner, `can_be_on_off_in_pipeline`, `is_to_run`.
  - `TYPE_OF_USE_televir_global`, `TYPE_OF_USE_televir_settings`, project types.
  - `Parameter` (`:225`): ordered by `sequence_out`; `PARAMETER_char_list` is
    used for `--db` combo lists.

### Default templates and seeding

- `settings/default_parameters.py`
  - `__init__`: builds `Utility_Pipeline_Manager` and loads
    `get_software_db_dict()`, `get_host_dbs()`, `get_filter_dbs()`.
  - Software-specific builders such as `get_centrifuge_default()`,
    `get_kraken2_default()`, `get_kaiju_default()`, `get_diamond_default()`,
    `get_krakenuniq_default()`, `get_blast_default()`,
    `get_fastviromeexplorer_default()`, `get_desamba_default()`,
    `get_minimap2_map_assembly_default()`, `get_bowtie2_*`,
    `get_minimap2_*`, and host/filter-DB builders.
  - Each builder sets software metadata and returns a list of `Parameter`
    objects. `--db` is `PARAMETER_char_list`, `can_change=True`, and
    `parameter = dbs_available[0]`.
  - Dispatch: `get_vect_parameters()` (Centrifuge branch around `:1315`) is used
    when rebuilding a given `Software`.
  - Versioning: `get_software_parameters_version()` and
    `_get_software_obsolete()` must be updated when adding/removing parameters
    for an existing software.
- `settings/default_software.py`
  - `test_all_defaults_pathogen_identification()` (`:312`) enumerates every
    TELEVIR software, technology, and polyvalent pipeline step. Centrifuge
    examples are around `:601-643`.
  - `test_default_db()` (`:1044`) -> `assess_db_dependency_met()` (`:1015`) ->
    persistence.
  - `assess_db_dependency_met()`:
    - special-cases `BWA-Filter`;
    - for non-settings software in `PIPELINE_STEPS_DB_DEPENDENT`, requires
      `check_software_db_available(software_name)`;
    - exempts `Metaphlan`.
  - `get_parameters()` dispatch (`:1748`), plus per-software
    `get_*_parameters()` wrappers (e.g. `get_centrifuge_parameters`).
  - `reset_user_software()` removes and re-seeds defaults; needed to refresh
    baked `--db` defaults after new DB rows are registered.

### Utility DB and "dbs_available"

- `pathogen_identification/utilities/utilities_televir_dbs.py`
  - SQLite registry: `<docker_app_directory>/utility_local.db`.
  - Tables: `software` and `database` (columns include `name`, `db_category`,
    `db_name`, `db_type`, `path`, `installed`, `software`, `date`, `version`,
    `source_url`, `file_mod_date`, `description`).
  - `DatabaseItem`: derives `db_category`/`db_name` from `name/category`; defaults
    `db_type` to the software value.
  - `Utility_Repository.upsert_database(record)` (`:368`) safely inserts/replaces
    a row scoped by `name` + `db_category` using bound parameters. Prefer it
    over legacy `add_software`/`add_database` (not used by new builders).
- `pathogen_identification/utilities/utilities_pipeline.py`
  - `UtilityDB` (`:707+`): queries `database` by `db_category` / `db_type`
    (`get_software_dbs`, `get_host_dbs`, `get_filter_dbs`,
    `get_unique_categories`). Drops rows with null `path`.
  - `Utility_Pipeline_Manager` (`:774+`):
    - `get_software_db_dict()` (`:899+`): maps `db_category` -> unique list of
      `path` values. This is the `software_dbs_dict` used by most default
      builders.
    - `get_from_software_db_dict()` (`:955+`): resolves name variants via
      `_get_name_possibilities()` (exact, lowercase, prefix before `_`/`-`,
      hyphen-to-underscore).
    - `get_from_host_db()`: host DB tuples `(path, file_str)`; host rows selected
      by technology/software; `db_type == "host"`.
    - `get_from_filter_dbs()`: filter DB tuples for `BWA-Filter`/validation;
      `db_type == "filter"`.
    - `check_software_db_available()` (`:892`): checks the `software` table via
      `Utility_Repository.check_exists("software", name.lower())`.
    - `check_software_is_installed()`: checks binary under
      `Televir_Metadata.BINARIES`.
- `settings/forms.py` (`:433+`)
  - Builds `--db` dropdown choices for `PIPELINE_STEPS_DB_DEPENDENT` software:
    host depletion uses `get_from_host_db()`; other steps use
    `get_from_software_db_dict(software.name.lower(), [])`.

### Runtime consumption

- `pathogen_identification/modules/object_classes.py`
  - `SoftwareDetail.extract_db()` / `extract_args()` / `excise_db_from_args()`
    read the `--db` value from the parameter string and turn it into `self.db`.
- `pathogen_identification/modules/classification_class.py`
  - Classifier wrappers consume `db_path` directly:
    - Centrifuge: `-x <db_path>` (`run_centrifuge`, `:896+`)
    - Kraken2 / Krakenuniq: `--db <db_path>`
    - Kaiju expects the `.fmi` path and finds `nodes.dmp` beside it
    - BLAST splits `db_path` into directory + basename
    - FastViromeExplorer uses `-i <db_path>`
  - Therefore the utility DB `path` format must match what each classifier
    expects (Centrifuge index prefix vs Kraken2 directory vs FASTA path).

### New database builders and registries

- `pathogen_identification/utilities/centrifuge_db.py`
  - Exporter reads INSaFLU reference tables (`ReferenceSourceFileMap`) and
    writes accession FASTA + conversion table.
  - Taxonomy validates NCBI `nodes.dmp` / `names.dmp`.
  - Naming: `<ref_db>/centrifuge/centrifuge_<YYYYMMDD>` with `.tmp` build base.
  - Builder runs `centrifuge-build`, verifies with `centrifuge-inspect`, and
    promotes tmp files.
  - `CentrifugeDBRegistry` (`:325`): `db_category="centrifuge"`,
    `db_type="classification"`, `software="centrifuge"`, `path=final_base`;
    `register()` calls `Utility_Repository.upsert_database()`.
- `pathogen_identification/utilities/kraken2_db.py`
  - Reuses exporter/taxonomy registry; adds `merged.dmp` handling, staging,
    `k2 build`/`k2 inspect` verification, and directory promotion.
  - `Kraken2DBRegistry` (`:235`): category/software `kraken2`,
    `db_type="classification"`, path is the DB directory.
- `pathogen_identification/management/commands/build_centrifuge_db.py`
- `pathogen_identification/management/commands/build_kraken2_db.py`
  - CLI flow: dry-run checks -> process lock -> export -> build -> verify ->
    promote -> register only after final path is in place.
- Management command names also need process helpers in
  `managing_files/models.py` (`get_name_build_centrifuge_db`,
  `get_name_build_kraken2_db`).

---

## 3. Database row conventions

- `db_category` must match the lookup key used by defaults/UI. Most default
  builders call `software_dbs_dict.get(software.name.lower(), ["None"])`, so
  `db_category` should normally be the lowercase software name
  (`centrifuge`, `kraken2`, `kaiju`, ...).
- Where `get_from_software_db_dict` is used, prefix matching handles names like
  `Minimap2_asm` -> `minimap2` and `BWA-Filter` -> `bwa`/`bwa_filter`.
- `db_type` distinguishes:
  - `classification` for read/contig classifiers;
  - `host` for host-depletion DBs;
  - `filter` for BWA filter DBs.
- `installed` is stored as text in existing rows (`"True"`).
- `path` is consumed as-is; choose prefix vs directory vs file according to the
  classifier command line.
- The `software` table is the installation/binary registry checked by
  `assess_db_dependency_met`; it is distinct from the `database` table.

---

## 4. Generic checklist: adding a DB-dependent TELEVIR software

1. **Add constants** in `constants/software_names.py`:
   - binary path, name, extended name, version, default args;
   - add to `DICT_SOFTWARE_RELATION` for each supported technology;
   - add to `polyvalent_software` + `polyvalent_software_pipelines` if it runs
     in more than one pipeline step;
   - add getters if other modules use getter access.
2. **Register binary/env mapping** in
   `Televir_Metadata_Constants.BINARIES["software"]` in `constants/constants.py`.
3. **Confirm pipeline steps** in `settings/constants_settings.py` and add the
   step to `pathogen_identification/constants_settings.py`
   `PIPELINE_STEPS_DB_DEPENDENT` if it needs a DB.
4. **Define DB builder/registry** (if INSaFLU builds the DB itself):
   - follow `centrifuge_db.py` / `kraken2_db.py` patterns: naming, validation,
     tmp build, verification, promote, then register;
   - registry record fields: `name`, `db_category`, `db_name`, `db_type`,
     `software`, `path`, `installed`, `date`, `description`;
   - add management command + process helper name if long-running.
5. **Add default parameter builder** in `settings/default_parameters.py`:
   - create `Software` metadata: name, extended name, version, technology,
     `pipeline_step`, owner, flags;
   - load DB choices using `software_dbs_dict.get(software.name.lower(), ["None"])`
     or `get_from_software_db_dict` / host / filter helpers as appropriate;
   - create ordered `Parameter` rows; add `--db` as `PARAMETER_char_list`;
   - add dispatch branches in `get_vect_parameters()` and
     `DefaultSoftware.get_parameters()`;
   - add a `get_*_parameters()` wrapper in `DefaultSoftware` if needed;
   - bump `version_parameters` / obsolete handling if changing existing
     software.
6. **Add seed calls** in `DefaultSoftware.test_all_defaults_pathogen_identification()`
   for every technology and polyvalent pipeline step.
7. **Verify UI and runtime wiring**:
   - `settings/forms.py` `ParameterForm` must populate `--db` choices for the
     software/pipeline step;
   - classifier wrapper must accept the DB `path` format;
   - ensure `SoftwareDetail` extraction finds the parameter.
8. **Update tests**:
   - seed counts in `pathogen_identification/tests.py`
     (`Televir_Software_Test.test_software_created`);
   - builder/registry unit tests (new module under
     `pathogen_identification/tests/`);
   - default parameter and DB availability tests.
9. **Re-seed/reset users** after changing defaults or adding DB rows:
   `reset_user_software()` or seed on user settings access; existing
   `Parameter` rows hold stale `--db` values.

---

## 5. Known pitfalls and observations

- **Dependency gate checks `software`, not `database`**: registering a
  `database` row via `build_*_db` does not by itself satisfy
  `assess_db_dependency_met`; a `software` table entry is also required. No
  current repository code populates `software` rows (legacy `add_software` is
  unused), so dev/test environments rely on a pre-populated
  `utility_local.db` for TELEVIR defaults to be seeded.
- **Two DB lookup styles coexist**:
  - raw dict: `software_dbs_dict.get(software.name.lower(), ["None"])`
    (Centrifuge, Kraken2, Krakenuniq, Kaiju, Diamond, BLAST, deSamba,
    FastViromeExplorer, etc.);
  - normalized helper: `get_from_software_db_dict()` (Minimap2 assembly
    default and UI form).
  Mismatched category naming silently produces `--db None`.
- **Missing DBs do not fail loudly**: default builders fall back to `["None"]`
  and seed `--db None`; gates only block seeding if the `software` table check
  fails.
- **Seeded defaults are snapshots**: new DB rows require resetting/rebuilding
  user software defaults to become selected.
- **Path format differs by tool**: Centrifuge stores the index prefix
  (`.../centrifuge_YYYYMMDD`); Kraken2 stores the DB directory; Kaiju expects
  the `.fmi` path with `nodes.dmp` alongside; BLAST resolves dir + basename.
- **Multi-step software**: missing `polyvalent_software*` entries or missing
  seed calls yields fewer `Software` rows than expected and breaks pipeline
  trees.
- **Observed unrelated defect**: `get_bwa_default()` constructs a `Software`
  with `SOFTWARE_BLAST_name` (copy/paste mismatch).
- **Line numbers drift**: use file paths and symbol names as the stable
  reference; line numbers above are for current `ubuntu-develop`.

---

## 6. Verification checklist for changes

- Run targeted builder/registry tests:
  `pytest pathogen_identification/tests/test_centrifuge_db.py`
  `pytest pathogen_identification/tests/test_kraken2_db.py`
- Run settings/default tests:
  `python3 manage.py test settings.tests`
  `python3 manage.py test pathogen_identification.tests.Televir_Software_Test`
- Confirm `utility_local.db` rows have expected `db_category`, `db_type`,
  `software`, `path` (`SELECT name, db_category, db_type, software, path FROM
  database WHERE db_category='<software>'`).
- Confirm Django persisted `Software` rows and `--db` parameters for each
  technology/pipeline step.
- Confirm the settings UI lists DB choices and the classifier resolves the path
  at runtime.
