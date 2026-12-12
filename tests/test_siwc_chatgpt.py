import base64
import io
import json
import sys
from types import SimpleNamespace

import pytest

from bioimage_quant import siwc_chatgpt as siwc


class MemoryKeyring:
    def __init__(self):
        self.values = {}

    def get_password(self, service, key):
        return self.values.get((service, key))

    def set_password(self, service, key, value):
        self.values[(service, key)] = value


def test_pkce_challenge_is_sha256_of_verifier():
    verifier, challenge = siwc._pkce()
    assert len(verifier) >= 43
    import hashlib
    assert challenge == siwc._b64url(hashlib.sha256(verifier.encode("ascii")).digest())


def test_account_tokens_are_saved_in_keyring_and_registry_has_no_tokens(monkeypatch):
    store = MemoryKeyring()
    monkeypatch.setattr(siwc, "_keyring", lambda: store)
    account = siwc._save_account({
        "client_id": "client-123", "subject": "subject", "email": "user@example.com",
        "scopes": ["chatgpt.tokens.use.direct"], "access_token": "secret-access",
        "refresh_token": "secret-refresh", "id_token": "secret-id", "expires_at": 123,
    })
    registry = json.loads(store.get_password(siwc.SERVICE, siwc.REGISTRY_KEY))
    assert account["client_id"] == "client-123"
    assert "secret-access" not in json.dumps(registry)
    assert store.get_password(siwc.SERVICE, siwc._slot("client-123", "refresh_token")) == "secret-refresh"
    assert siwc.active_account()["email"] == "user@example.com"


def test_keyring_rejects_insecure_backend(monkeypatch):
    class PlaintextBackend:
        priority = 1

    monkeypatch.setitem(sys.modules, "keyring", SimpleNamespace(get_keyring=lambda: PlaintextBackend()))
    with pytest.raises(ValueError, match="secure|Credential Manager"):
        siwc._keyring()


def test_stream_response_uses_no_storage_streaming_and_image_input(monkeypatch):
    events = b"".join([
        b'data: {"type":"response.output_text.delta","delta":"{\\"ok\\":"}\n\n',
        b'data: {"type":"response.output_text.delta","delta":"true}"}\n\n',
        b'data: {"type":"response.completed"}\n\n',
    ])
    captured = {}

    class Response(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *_args):
            self.close()

    def fake_urlopen(request, timeout):
        captured["request"] = request
        captured["timeout"] = timeout
        return Response(events)

    monkeypatch.setattr(siwc.urllib.request, "urlopen", fake_urlopen)
    image = b"tiny png bytes"
    assert siwc._stream_response("access", "model", "review", [image]) == '{"ok":true}'
    body = json.loads(captured["request"].data)
    assert body["store"] is False and body["stream"] is True
    assert body["input"][0]["content"][1]["image_url"] == "data:image/png;base64," + base64.b64encode(image).decode()
    assert captured["request"].get_header("Accept") == "text/event-stream"


def test_stream_response_rejects_unfinished_stream(monkeypatch):
    class Response(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *_args):
            self.close()

    monkeypatch.setattr(siwc.urllib.request, "urlopen", lambda *_args, **_kwargs: Response(b"data: [DONE]\n"))
    with pytest.raises(ValueError, match="response.completed"):
        siwc._stream_response("access", "model", "review", [])

