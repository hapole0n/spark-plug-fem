import json

from sparkfem.cli import main


def test_heat(capsys):
    main(["heat", "--nose", "14", "--load", "idle"])
    assert "too cold" in capsys.readouterr().out


def test_results_are_added_to_the_file(tmp_path):
    f = tmp_path / "r.json"
    f.write_text('{"other": 1}')
    main(["results", "--only", "june", "--out", str(f)])
    data = json.loads(f.read_text())
    assert data["other"] == 1
    assert data["june"]["own solution, V"] == [0.0, 12.0]
