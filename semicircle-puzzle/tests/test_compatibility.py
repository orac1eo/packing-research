"""Regression cases for signed-angle serialization and public validation."""

import io
import json
import math
import sys
from pathlib import Path

import pytest
from semicircle_packing.geometry import Semicircle

from semipack import cli, compatibility
from semipack.compatibility import Verdict, compare_file, signed_pose


@pytest.mark.parametrize(
    ("letter", "pairs"),
    [
        ("a", ((4, 5), (5, 12), (8, 9))),
        ("b", ((2, 10), (3, 13), (7, 12), (8, 9), (10, 14))),
        ("c", ()),
    ],
)
def test_round_nine_remote_decisions(letter, pairs):
    result = compare_file(Path(f"experiments/runs/r9{letter}_angles/candidate.json"))
    assert result["pinned"]["valid"]
    assert result["predicted"]["valid"] == (not pairs)
    assert result["predicted"]["pairs"] == pairs
    assert result["server"] is None


@pytest.mark.parametrize("theta", [-3.141593, -3.141592, 3.141592, 3.141593, 6.283185, -51.759615])
def test_signed_branch(theta):
    got = signed_pose(Semicircle(1, 2, theta))
    assert got.x == 1 and got.y == 2
    assert got.theta == round(math.atan2(math.sin(theta), math.cos(theta)), 6)


def test_public_validation_omits_auth_and_discards_unrelated_fields(monkeypatch):
    def open_request(request, timeout):
        assert timeout > 0
        assert request.full_url.endswith("/packing/validate")
        assert not request.has_header("Authorization")
        assert json.loads(request.data)["semicircles"][0]["theta"] == 6.4
        return io.BytesIO(b'{"valid":false,"errors":["Semicircles 4 and 3"],"extra":123}')

    monkeypatch.setattr(compatibility.urllib.request, "urlopen", open_request)
    assert compatibility.remote_verdict([Semicircle(0, 1, 6.4)]) == Verdict(False, None, ((3, 4),))


@pytest.mark.parametrize("body", [{}, {"valid": 1}, {"valid": True, "score": math.nan}])
def test_no_missing_or_ambiguous_verdict(body):
    with pytest.raises(ValueError):
        compatibility.decode_validation(body)


def test_cli_fails_closed_and_online_takes_precedence(monkeypatch, capsys):
    path = "solutions/round9_accepted.json"
    monkeypatch.setattr(sys, "argv", ["semipack", "preflight", path, "--online"])
    monkeypatch.setattr(compatibility, "remote_verdict", lambda _: Verdict(False, None, ((1, 3),)))
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 1
    report = json.loads(capsys.readouterr().out)
    assert report["predicted"]["valid"] and not report["server"]["valid"]

    def unavailable(_):
        raise TimeoutError("private response")

    monkeypatch.setattr(compatibility, "remote_verdict", unavailable)
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2
    assert "private response" not in capsys.readouterr().err


def test_pinned_cli_keeps_score_and_warns_about_remote_pairs(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["semipack", "validate", "solutions/round9_official.json"])
    cli.main()
    result = capsys.readouterr()
    assert json.loads(result.out)["score"] == 2.948527007600558
    assert "invalid" in result.err and "(10, 14)" in result.err


def test_round_one_score_discrepancy():
    result = compare_file(Path("solutions/round1_strict.json"))
    assert result["pinned"]["score"] == 2.9486927369055542
    assert result["predicted"]["score"] == 2.948692617913918
