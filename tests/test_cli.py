from prod_dmo_nbody import __version__, cli


def test_version(capsys):
    assert cli.main(["version"]) == 0
    assert capsys.readouterr().out.strip() == __version__


def test_suite_check_and_show(capsys):
    assert cli.main(["suite", "check"]) == 0
    assert "agrees with the code" in capsys.readouterr().out
    assert cli.main(["suite", "show", "--stage", "neutrinos"]) == 0
    out = capsys.readouterr().out
    assert "c00_L0252_N1701_pkd030" in out and "c01_" not in out and "246 runs" in out


def test_suite_check_reports_a_drift(tmp_path, capsys):
    path = tmp_path / "suite.yaml"
    assert cli.main(["suite", "generate", "--path", str(path)]) == 0
    path.write_text(path.read_text().replace("seed: 7272", "seed: 1"))
    assert cli.main(["suite", "check", "--path", str(path)]) == 1
    assert "differs from the code in: seed" in capsys.readouterr().err


def test_site_on_a_laptop_and_on_kraken(monkeypatch, capsys):
    monkeypatch.setenv("PDN_SITE", "laptop")
    assert cli.main(["site"]) == 0
    assert "PDN_DATA" in capsys.readouterr().out
    assert cli.main(["site", "--shell"]) == 0
    assert "export PDN_ENV=" in capsys.readouterr().out
    monkeypatch.setenv("PDN_SITE", "kraken-cpu")
    monkeypatch.delenv("PDN_PROJECT", raising=False)
    monkeypatch.delenv("PDN_DATA", raising=False)
    assert cli.main(["site"]) == 1
    assert "MISSING (required)" in capsys.readouterr().out
    assert cli.main(["site", "--shell"]) == 2
    assert "PDN_PROJECT" in capsys.readouterr().err


def test_documented_commands_are_those_of_the_parser(monkeypatch):
    import argparse
    from pathlib import Path

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "docs" / "_ext"))
    import pdn_tables

    text = pdn_tables.cli_reference()
    sub = next(a for a in cli.parser()._actions if isinstance(a, argparse._SubParsersAction))
    assert [line.split()[-1].strip("`") for line in text.splitlines() if line.startswith("## ")] == list(sub.choices)
    assert "| `--chunk <chunk>` |" in text
    assert "--reserve-s" not in text  # the pacing options of the tests are not documented
