"""The submission helper must drop everything outside its allow-list."""

from __future__ import annotations

from semipack.submit import _events, extract, redact


def test_redact_keeps_only_allow_listed_fields() -> None:
    payload = {
        "id": "abc",
        "score": 2.95,
        "author": "@someone",
        "token": "secret",
        "nested": {"rank": 3, "email": "x@example.com"},
        "items": [{"valid": True, "cookie": "c"}],
        "rank": {"id": "inner", "author": "@someone"},
        "errors": ["none"],
    }
    out = redact(payload)
    # Keys outside the allow-list are dropped together with everything below them.
    assert out == {"id": "abc", "score": 2.95, "rank": {"id": "inner"}, "errors": ["none"]}


def test_extract_finds_allow_listed_fields_at_any_depth() -> None:
    payload = {"type": "result", "result": {"id": "abc", "score": 2.95, "author": "@someone"}}
    assert extract(payload) == {"id": "abc", "score": 2.95}


def test_events_are_parsed_and_redacted() -> None:
    stream = (
        "data: {\"type\": \"stage\", \"stage\": \"validating\", \"author\": \"@someone\"}\n\n"
        "data: {\"type\": \"result\", \"result\": {\"id\": \"abc\", \"score\": 2.95, \"author\": \"@someone\"}}\n\n"
    )
    events = _events(stream)
    assert [e["event"] for e in events] == ["message", "message"]
    assert events[0]["fields"] == {}
    assert events[1]["fields"] == {"id": "abc", "score": 2.95}
