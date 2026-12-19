import pytest
import responses

from protease_pockets.http_cache import CacheMiss, HttpClient, HttpError


@responses.activate
def test_cache_and_offline_replay(tmp_path):
    responses.add(responses.GET, "https://example.org/api", json={"x": 1}, status=200)
    client = HttpClient(tmp_path, min_interval_s=0)
    first = client.request("GET", "https://example.org/api", params={"q": "a"})
    assert first.json() == {"x": 1} and not first.from_cache
    offline = HttpClient(tmp_path, offline=True)
    again = offline.request("GET", "https://example.org/api", params={"q": "a"})
    assert again.from_cache and again.json() == {"x": 1}
    assert len(responses.calls) == 1
    with pytest.raises(CacheMiss):
        offline.request("GET", "https://example.org/api", params={"q": "other"})


@responses.activate
def test_post_body_is_part_of_cache_key(tmp_path):
    responses.add(responses.POST, "https://example.org/q", json={"n": 1})
    responses.add(responses.POST, "https://example.org/q", json={"n": 2})
    client = HttpClient(tmp_path, min_interval_s=0)
    assert client.post_json("https://example.org/q", {"a": 1}) == {"n": 1}
    assert client.post_json("https://example.org/q", {"a": 2}) == {"n": 2}
    assert client.post_json("https://example.org/q", {"a": 1}) == {"n": 1}  # cached


@responses.activate
def test_http_error_not_cached(tmp_path):
    responses.add(responses.GET, "https://example.org/missing", status=404)
    client = HttpClient(tmp_path, min_interval_s=0)
    with pytest.raises(HttpError):
        client.request("GET", "https://example.org/missing")
