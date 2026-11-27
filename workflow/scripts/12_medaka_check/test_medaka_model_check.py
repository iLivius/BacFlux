"""Unit tests for medaka_model_check.py — the pure name-handling logic, plus
main()'s branching with the three Medaka helpers monkeypatched.

Only list_available_models(), resolve_from_reads() and download_model() shell out
to the tool, and every test that reaches one of them swaps in a stub, so this
file runs with no Medaka install, no basecalled reads and no model download.

Why the branching is worth pinning down: rule check_medaka_model runs the script
right after read filtering and the assembler waits on its output, so what main()
decides here is whether a long-read run stops in seconds or spends an hour in
Flye first and only then discovers the model is unusable.

The last two blocks cover the flow-cell guide that every failure message carries,
and the start-up warning 00_common.smk prints when a named model is for another
flow cell than the one the read headers name. Those tests write small FASTQ files
of their own into pytest's temporary folder.

Run: pytest workflow/scripts/12_medaka_check/test_medaka_model_check.py
"""

import gzip

import medaka_model_check as mc


# ── The model menu a real Medaka install prints ─────────────────────────────
# A small but representative slice of a real `medaka tools list_models`, covering
# the naming shapes the tokenizer must handle: old gNNN names with/without a
# device token, new vX.Y.Z names with pore/speed, and variant/snp models.
AVAILABLE = [
    "r103_fast_g507", "r103_hac_g507", "r103_sup_g507",
    "r103_hac_variant_g507",
    "r941_min_fast_g507", "r941_min_hac_g507", "r941_min_sup_g507",
    "r941_min_hac_variant_g507", "r941_min_hac_snp_g507",
    "r941_prom_fast_g507", "r941_prom_hac_g507", "r941_prom_sup_g507",
    "r1041_e82_400bps_fast_g615", "r1041_e82_400bps_hac_v5.2.0",
    "r1041_e82_400bps_sup_v5.2.0", "r1041_e82_400bps_sup_variant_v5.0.0",
]


# ── Splitting a model name into flowcell, device, accuracy and version ──────
# Medaka model names are underscore-joined but not fixed-width: some carry a
# min/prom device token and some do not, and the version tag is either gNNN or
# vX.Y.Z. tokenize() therefore classifies token by token, and these tests cover
# each shape the real menu above contains. Everything the tokenizer does not
# recognise (pore e82, speed 400bps, network suffixes) stays in the name but is
# not matched on.

def test_tokenize_old_style_with_device():
    t = mc.tokenize("r941_min_hac_g507")
    assert t["flowcell"] == "r941"
    assert t["device"] == "min"
    assert t["accuracy"] == "hac"
    assert t["version"] == "g507"
    assert t["is_variant"] is False


def test_tokenize_no_device_token():
    # r103 names carry no min/prom token; device must come back None, not crash.
    t = mc.tokenize("r103_fast_g507")
    assert t["flowcell"] == "r103"
    assert t["device"] is None
    assert t["accuracy"] == "fast"
    assert t["version"] == "g507"


def test_tokenize_new_style_version_and_pore():
    t = mc.tokenize("r1041_e82_400bps_sup_v5.2.0")
    assert t["flowcell"] == "r1041"
    assert t["accuracy"] == "sup"
    # First version-like token (v5.2.0) wins; pore/speed are ignored for matching.
    assert t["version"] == "v5.2.0"


def test_tokenize_flags_variant_and_snp():
    assert mc.tokenize("r941_min_hac_variant_g507")["is_variant"] is True
    assert mc.tokenize("r941_min_hac_snp_g507")["is_variant"] is True


# ── Narrowing the menu when the configured model is wrong ───────────────────
# The whole value of failing early is lost if the error just says "not available"
# against a list of 80 names. suggest() keeps only the models sharing whatever
# axes the bad name did get right, so the fix is usually the single line above or
# below. variant/snp models are stripped first: they are for variant CALLING, and
# offering one as a polishing model would be a wrong answer, not a near miss.

def test_consensus_models_drops_variant_and_snp():
    kept = mc.consensus_models(AVAILABLE)
    assert "r941_min_hac_g507" in kept
    assert "r941_min_hac_variant_g507" not in kept
    assert "r941_min_hac_snp_g507" not in kept
    assert "r1041_e82_400bps_sup_variant_v5.0.0" not in kept


def test_suggest_narrows_on_a_version_typo():
    # A plausible typo: right flowcell/device/accuracy, wrong version tag.
    text = mc.suggest("r941_min_hac_g999", AVAILABLE)
    assert "r941_min_hac_g507" in text          # the obvious correct pick is shown
    assert "r941_prom_hac_g507" not in text     # different device — excluded
    assert "r103_fast_g507" not in text         # different flowcell — excluded
    assert "variant" not in text                # variant models never suggested


def test_suggest_falls_back_to_full_table_when_unrecognisable():
    text = mc.suggest("totally-bogus-name", AVAILABLE)
    # No recognisable axis — show the whole consensus menu rather than nothing.
    assert "r941_min_hac_g507" in text
    assert "r1041_e82_400bps_sup_v5.2.0" in text


def test_suggest_narrows_on_flowcell_only():
    # Only the flowcell is recognisable — narrow by flowcell alone.
    text = mc.suggest("r1041_somethingwrong", AVAILABLE)
    assert "r1041_e82_400bps_hac_v5.2.0" in text
    assert "r941_min_hac_g507" not in text


# ── main(): an explicit model out of the config ─────────────────────────────
# The user set parameters.<mode>.medaka_model to a name. main() writes the model
# to --out on success and rule long_read_consensus reads it back, so the model is
# resolved once for the run rather than a second time inside the polishing rule.
# An invalid name must exit 1 BEFORE the assembler starts, and must write no
# --out file at all: that file IS the model name Medaka will be handed, so there
# is no such thing as a half-valid one.

def test_main_explicit_valid(tmp_path, monkeypatch):
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "download_model", lambda model: None)
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "r941_min_hac_g507", "--reads", "x.fastq",
                  "--out", str(out)])
    assert rc == 0
    assert out.read_text().strip() == "r941_min_hac_g507"


# ── main(): a named model's weights are fetched by the check ────────────────
# Medaka ships the weights of only a few models and downloads the rest the first
# time they are used. The check, a local rule, fetches them, so the polishing
# job on a compute node never needs the internet. A model that cannot be fetched
# must stop the run here, before the assembler, with Medaka's own message.

def test_main_explicit_valid_asks_for_its_weights(tmp_path, monkeypatch):
    asked = []
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "download_model", lambda model: asked.append(model))
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "r941_min_hac_g507", "--reads", "x.fastq",
                  "--out", str(out)])
    assert rc == 0
    assert asked == ["r941_min_hac_g507"]


def test_main_explicit_valid_but_weights_unreachable_fails(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "download_model",
                        lambda model: "ConnectionError: could not reach github.com")
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "r941_min_hac_g507", "--reads", "x.fastq",
                  "--out", str(out)])
    assert rc == 1
    assert not out.exists()
    err = capsys.readouterr().err
    assert "could not be downloaded" in err
    assert "could not reach github.com" in err


def test_main_local_model_file_is_not_downloaded(tmp_path, monkeypatch):
    # A model FILE the user points at needs no download.
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)

    def must_not_download(model):
        raise AssertionError("download_model must not run for a model file")

    monkeypatch.setattr(mc, "download_model", must_not_download)
    model_file = tmp_path / "custom_model.tar.gz"
    model_file.write_text("x")
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", str(model_file), "--reads", "x.fastq", "--out", str(out)])
    assert rc == 0


def test_download_model_asks_for_that_model_only(monkeypatch):
    # Without --models, Medaka would download every model it knows.
    seen = {}

    class Done:
        returncode = 0
        stderr = ""

    def fake_run(command, **kwargs):
        seen["command"] = command
        return Done()

    monkeypatch.setattr(mc.subprocess, "run", fake_run)
    assert mc.download_model("r941_min_hac_g507") is None
    assert seen["command"] == ["medaka", "tools", "download_models", "--models",
                               "r941_min_hac_g507"]


def test_main_explicit_local_file_accepted_as_is(tmp_path, monkeypatch):
    # A path to a real file on disk is accepted without list validation
    # (Medaka -m accepts a file). Preserves v1's escape hatch.
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    model_file = tmp_path / "custom_model.tar.gz"
    model_file.write_text("x")
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", str(model_file), "--reads", "x.fastq", "--out", str(out)])
    assert rc == 0
    assert out.read_text().strip() == str(model_file)


def test_main_explicit_invalid_fails_with_suggestion(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "r941_min_hac_g999", "--reads", "x.fastq",
                  "--out", str(out)])
    assert rc == 1
    assert not out.exists()
    assert "r941_min_hac_g507" in capsys.readouterr().err


# ── main(): auto mode, where Medaka answers with a PATH ─────────────────────
# Auto mode means the user left medaka_model empty and Medaka infers the model
# from the basecaller tag in the filtlong FASTQ headers.
#
# The realistic thing `medaka tools resolve_model` prints: a PATH to the model
# file, NOT a bare name — so it is NEVER a member of the (bare-name) AVAILABLE
# list. Auto mode must accept it anyway (it is a valid `-m` argument). An earlier
# version required the resolved value to be in AVAILABLE, which failed every
# real auto run.
RESOLVED_PATH = "/opt/medaka/data/r1041_e82_400bps_bacterial_methylation_model_pt.tar.gz"


def test_main_auto_success_accepts_a_path_not_in_the_name_list(tmp_path, monkeypatch):
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "resolve_from_reads", lambda reads: (RESOLVED_PATH, None))
    assert RESOLVED_PATH not in AVAILABLE          # guard: it is a path, not a name
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "", "--reads", "x.fastq", "--out", str(out)])
    assert rc == 0
    assert out.read_text().strip() == RESOLVED_PATH


def test_main_auto_failure_shows_medakas_reason_and_the_menu(tmp_path, monkeypatch, capsys):
    # Medaka's own last lines say WHY auto failed (no tag, unknown tag, or no
    # internet for the weights), so they come first in the message.
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "resolve_from_reads",
                        lambda reads: (None, "ValueError: Model could not be downloaded."))
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "", "--reads", "x.fastq", "--out", str(out)])
    assert rc == 1
    assert not out.exists()
    err = capsys.readouterr().err
    assert "could not work out a model" in err
    assert "Model could not be downloaded." in err
    assert "r941_min_hac_g507" in err


# ── main(): the opt-in fallback from a bad explicit model to auto ───────────
# parameters.<mode>.medaka_model_fallback_auto, default off. It only ever loosens
# the failure: an invalid explicit model may be replaced by an auto-inferred one,
# loudly, and if auto cannot help either the run still stops. The warning is part
# of the contract — silently polishing with a model the user did not choose is
# the thing this whole script exists to prevent.

def test_main_middle_option_falls_back_to_auto(tmp_path, monkeypatch, capsys):
    # Invalid explicit model, fallback on, auto succeeds — use auto and warn.
    # Auto returns a PATH (as real medaka does), which must be accepted.
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "resolve_from_reads", lambda reads: (RESOLVED_PATH, None))
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "r941_min_hac_g999", "--reads", "x.fastq",
                  "--fallback-to-auto", "true", "--out", str(out)])
    assert rc == 0
    assert out.read_text().strip() == RESOLVED_PATH
    assert "WARNING" in capsys.readouterr().err


def test_main_middle_option_but_auto_also_fails(tmp_path, monkeypatch):
    # Invalid explicit, fallback on, but auto can't help either — still fail.
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "resolve_from_reads", lambda reads: (None, "no tag"))
    out = tmp_path / "model.txt"
    rc = mc.main(["--model", "r941_min_hac_g999", "--reads", "x.fastq",
                  "--fallback-to-auto", "true", "--out", str(out)])
    assert rc == 1
    assert not out.exists()


# ── The flow-cell guide in every message that asks for a model ──────────────
# Whoever reads one of these failure messages is about to choose a model by hand
# from a table of some fifty. Medaka's models are made for one kind of flow cell,
# so the guide to choosing by flow cell (FLOWCELL_GUIDE) must be in the message,
# and before the table.

def test_auto_failure_puts_the_flowcell_guide_before_the_table(tmp_path, monkeypatch, capsys):
    # The failure R9.4.1 reads with a basecaller name give: Medaka has no
    # bacterial model for them.
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "resolve_from_reads", lambda reads: (
        None, "RuntimeError: --bacteria specified but input data was not compatible."))
    rc = mc.main(["--model", "", "--reads", "x.fastq", "--out", str(tmp_path / "model.txt")])
    assert rc == 1
    err = capsys.readouterr().err
    assert mc.FLOWCELL_GUIDE in err
    assert "which is every R9.4.1 one" in err
    # r941_prom_sup_g507 is in the table only, not in the guide.
    assert err.index(mc.FLOWCELL_GUIDE) < err.index("r941_prom_sup_g507")


def test_unknown_explicit_model_gets_the_flowcell_guide(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    rc = mc.main(["--model", "r1041_bacterial", "--reads", "x.fastq",
                  "--out", str(tmp_path / "model.txt")])
    assert rc == 1
    assert mc.FLOWCELL_GUIDE in capsys.readouterr().err


def test_failed_fallback_gets_the_flowcell_guide(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(mc, "list_available_models", lambda: AVAILABLE)
    monkeypatch.setattr(mc, "resolve_from_reads", lambda reads: (None, "no tag"))
    rc = mc.main(["--model", "r941_min_hac_g999", "--reads", "x.fastq",
                  "--fallback-to-auto", "true", "--out", str(tmp_path / "model.txt")])
    assert rc == 1
    assert mc.FLOWCELL_GUIDE in capsys.readouterr().err


# ── The flow cell in the read headers: the start-up warning ─────────────────
# 00_common.smk (section 9c) calls header_flowcell_warning() for every sample when
# medaka_model names a model. The headers below follow the three fields Medaka's
# own auto mode reads; the read IDs and run IDs are made up.

# Dorado through MinKNOW: basecall_model_version_id=<model>.
R10_HEADER = ("@0a1b2c3d-0000-4000-8000-000000000001 runid=run1 read=1 ch=12 "
              "start_time=2024-05-01T10:00:00Z flow_cell_id=PAW00000 "
              "basecall_model_version_id=dna_r10.4.1_e8.2_400bps_sup@v4.3.0")
# The field older MinKNOW versions write: model_version_id=<model>, here a Guppy
# R9.4.1 model.
R9_HEADER = ("@0a1b2c3d-0000-4000-8000-000000000002 runid=run1 read=2 ch=7 "
             "start_time=2021-06-01T10:00:00Z flow_cell_id=FAP00000 "
             "model_version_id=2021-05-17_dna_r9.4.1_minion_384_d37a2ab9")
# Dorado SAM output converted to FASTQ: the read group RG:Z:<run>_<model>_<barcode>.
SAM_READ_GROUP_HEADER = ("@0a1b2c3d-0000-4000-8000-000000000003\t"
                         "RG:Z:run1_dna_r10.4.1_e8.2_400bps_hac@v4.2.0_barcode01")
# What a download from SRA or ENA looks like: the comment is gone.
SRA_HEADER = "@SRR30870266.1 a341de04-0299-45c1-ab07-998673d10f63/1"


def write_fastq(path, headers):
    """Write one four-line FASTQ record per header, with a short made-up read;
    gzip-compressed when the name ends in .gz."""
    if str(path).endswith(".gz"):
        handle = gzip.open(path, "wt")
    else:
        handle = open(path, "w")
    with handle:
        for header in headers:
            handle.write(f"{header}\nACGTACGTAC\n+\n##########\n")
    return str(path)


def test_each_header_field_names_the_flowcell(tmp_path):
    cases = [
        (R10_HEADER, "r1041", "dna_r10.4.1_e8.2_400bps_sup@v4.3.0"),
        (R9_HEADER, "r941", "2021-05-17_dna_r9.4.1_minion_384_d37a2ab9"),
        (SAM_READ_GROUP_HEADER, "r1041", "run1_dna_r10.4.1_e8.2_400bps_hac@v4.2.0_barcode01"),
    ]
    for number, (header, token, basecaller) in enumerate(cases):
        reads = write_fastq(tmp_path / f"reads_{number}.fastq", [header] * 3)
        assert mc.flowcells_in_read_headers(reads) == {token: basecaller}


def test_reads_downloaded_from_sra_name_no_flowcell(tmp_path):
    reads = write_fastq(tmp_path / "sra.fastq.gz", [SRA_HEADER] * 5)
    assert mc.flowcells_in_read_headers(reads) == {}


def test_gzipped_reads_are_read(tmp_path):
    reads = write_fastq(tmp_path / "reads.fastq.gz", [R9_HEADER] * 3)
    assert set(mc.flowcells_in_read_headers(reads)) == {"r941"}


def test_only_the_first_reads_are_read(tmp_path):
    # 100 reads without a basecaller name, then one with it: the default of 100
    # reads stops before it, as Medaka's own auto mode does.
    reads = write_fastq(tmp_path / "reads.fastq", [SRA_HEADER] * 100 + [R9_HEADER])
    assert mc.flowcells_in_read_headers(reads) == {}
    assert set(mc.flowcells_in_read_headers(reads, max_reads=101)) == {"r941"}


def test_a_file_that_cannot_be_read_gives_nothing(tmp_path):
    # A warning check must never stop the run; the run's own steps report the file.
    empty_gz = tmp_path / "empty.fastq.gz"
    empty_gz.write_bytes(b"")
    not_gzip = tmp_path / "plain_text.fastq.gz"
    not_gzip.write_text(R9_HEADER + "\nACGT\n+\n####\n")
    assert mc.flowcells_in_read_headers(str(tmp_path / "missing.fastq")) == {}
    assert mc.flowcells_in_read_headers(str(empty_gz)) == {}
    assert mc.flowcells_in_read_headers(str(not_gzip)) == {}


def test_warning_when_the_model_is_for_another_flowcell(tmp_path):
    reads = write_fastq(tmp_path / "S1_ont.fastq.gz", [R9_HEADER] * 3)
    warning = mc.header_flowcell_warning(
        "S1", "r1041_e82_400bps_bacterial_methylation", reads,
        "parameters.nanopore.medaka_model")
    assert warning.startswith("[BacFlux] WARNING sample S1: parameters.nanopore.medaka_model "
                              "is r1041_e82_400bps_bacterial_methylation")
    assert "a Medaka model for R10.4.1 flow cells" in warning
    assert "2021-05-17_dna_r9.4.1_minion_384_d37a2ab9, which is for R9.4.1 flow cells" in warning
    assert "The run goes on." in warning


def test_the_check_works_in_both_directions(tmp_path):
    # An R9.4.1 model named for R10.4.1 reads is the same mistake the other way round.
    reads = write_fastq(tmp_path / "S2_ont.fastq", [R10_HEADER] * 3)
    warning = mc.header_flowcell_warning("S2", "r941_min_hac_g507", reads,
                                         "parameters.hybrid.medaka_model")
    assert "a Medaka model for R9.4.1 flow cells" in warning
    assert "which is for R10.4.1 flow cells" in warning


def test_no_warning_when_the_flowcells_match(tmp_path):
    reads = write_fastq(tmp_path / "S1_ont.fastq", [R9_HEADER] * 3)
    assert mc.header_flowcell_warning("S1", "r941_min_hac_g507", reads,
                                      "parameters.nanopore.medaka_model") is None


def test_no_warning_without_a_basecaller_name(tmp_path):
    reads = write_fastq(tmp_path / "S1_ont.fastq", [SRA_HEADER] * 3)
    assert mc.header_flowcell_warning("S1", "r1041_e82_400bps_bacterial_methylation", reads,
                                      "parameters.nanopore.medaka_model") is None


def test_a_model_file_is_compared_by_its_file_name(tmp_path):
    reads = write_fastq(tmp_path / "S1_ont.fastq", [R9_HEADER] * 3)
    named_file = "/models/r1041_e82_400bps_bacterial_methylation_model_pt.tar.gz"
    unnamed_file = "/models/my_polishing_model.tar.gz"
    assert mc.header_flowcell_warning("S1", named_file, reads, "key") is not None
    # No flow-cell token in the name: nothing to compare.
    assert mc.header_flowcell_warning("S1", unnamed_file, reads, "key") is None
