"""Read pinned public Drive members inside the released Q3a Python child."""

import hashlib
import json
import re
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import HTTPRedirectHandler, ProxyHandler, build_opener


COMPLETION = "completion_manifest.json"
HEX_SHA256 = re.compile(r"[0-9a-f]{64}")
DRIVE_ID = re.compile(r"[A-Za-z0-9_-]{1,128}")
ENDPOINT = "https://drive.usercontent.google.com/download"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique_pairs(pairs):
    obj = {}
    for key, value in pairs:
        require(key not in obj, "duplicate JSON field")
        obj[key] = value
    return obj


def download(drive_id, count):
    """A bounded request to one public file with no login or redirect flow."""
    require(DRIVE_ID.fullmatch(drive_id), "Drive ID")

    class NoRedirect(HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            raise HTTPError(req.full_url, code, "Drive redirect refused", headers, fp)

    opener = build_opener(ProxyHandler({}), NoRedirect())
    url = ENDPOINT + "?" + urlencode({"id": drive_id, "export": "download"})
    with opener.open(url, timeout=20) as response:
        require(response.status == 200, "Drive HTTP status")
        require(response.headers.get_content_type() not in ("text/html", "application/xhtml+xml"),
                "Drive returned HTML")
        length = response.headers.get("Content-Length")
        require(length is None or (length.isascii() and length.isdecimal() and int(length) == count),
                "Drive content length")
        return response.read(count + 1)


class DriveSource:
    def __init__(self, onset, completion_pin, locators, fetch):
        self.onset = onset
        self.completion_pin = completion_pin
        self._locators = locators
        self._fetch = fetch
        self._ordered = None
        self._next = 0
        self._manifest_fetched = False

    def read(self, path):
        if path == COMPLETION:
            require(not self._manifest_fetched, "completion already requested")
            self._manifest_fetched = True
            pin = self.completion_pin
        else:
            require(self._ordered is not None and self._next < len(self._ordered)
                    and path == self._ordered[self._next][0], "member requested before verification or out of order")
            pin = self._ordered[self._next][1]
        drive_id, byte_count = self._locators[path]
        data = self._fetch(drive_id, byte_count)
        require(type(data) is bytes and len(data) == byte_count
                and hashlib.sha256(data).hexdigest() == pin, "Drive size or digest mismatch")
        if path != COMPLETION:
            self._next += 1
        return data

    def bind_manifest(self, raw, manifest):
        require(self._manifest_fetched and self._ordered is None and type(raw) is bytes
                and hashlib.sha256(raw).hexdigest() == self.completion_pin, "completion not verified")
        require(manifest["schema"] == "a0-completion-manifest/1" and manifest["kind"] == "capture"
                and manifest.get("inert", False) is False and type(manifest["onset"]) in (int, float)
                and manifest["onset"] == self.onset, "completion identity")
        ordered = []
        seen = {COMPLETION}
        for entry in manifest["files"]:
            path = entry["path"]
            pin = entry["sha256"]
            require(path not in seen and path in self._locators and type(entry["bytes"]) is int
                    and entry["bytes"] == self._locators[path][1]
                    and type(pin) is str and HEX_SHA256.fullmatch(pin), "member metadata")
            seen.add(path)
            ordered.append((path, pin))
        require(seen == self._locators.keys(), "completion inventory")
        self._ordered = ordered


def load_sources(raw, map_pin, completion_pins, members, fetch=download):
    """Validate native map bytes, without a network request or source opens."""
    require(type(raw) is bytes and 0 < len(raw) <= (1 << 20)
            and hashlib.sha256(raw).hexdigest() == map_pin, "Drive locator map pin")
    locators = json.loads(raw.decode("utf8"), object_pairs_hook=unique_pairs)
    require(locators["schema"] == "q3a-drive-locators/1"
            and [bundle["onset"] for bundle in locators["bundles"]] == [80, 90], "Drive locator map identity")
    sources = {}
    expected = set(members) | {COMPLETION}
    require(len(expected) == 201, "unexpected reader inventory")
    all_ids = set()
    for bundle in locators["bundles"]:
        onset = bundle["onset"]
        pin = completion_pins[str(onset)]
        require(type(pin) is str and HEX_SHA256.fullmatch(pin) and bundle["completion_sha256"] == pin,
                "Drive completion declaration")
        files = {}
        for entry in bundle["files"]:
            path, drive_id, count = entry["path"], entry["drive_id"], entry["size_bytes"]
            require(path in expected and path not in files and type(drive_id) is str
                    and DRIVE_ID.fullmatch(drive_id) and drive_id not in all_ids
                    and type(count) is int and 0 < count <= (16 << 20), "Drive locator member")
            files[path] = (drive_id, count)
            all_ids.add(drive_id)
        require(files.keys() == expected and files[COMPLETION][1] <= (1 << 20)
                and type(bundle["total_bytes"]) is int
                and sum(count for _, count in files.values()) == bundle["total_bytes"], "Drive locator inventory")
        sources[str(onset)] = DriveSource(onset, pin, files, fetch)
    return sources
