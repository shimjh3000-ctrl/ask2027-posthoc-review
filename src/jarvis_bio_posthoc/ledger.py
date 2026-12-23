"""Append-only audit ledger for the post-hoc verification layer.

SQLite, append-only (no UPDATE/DELETE exposed), recording every module run:
inputs, versions, hashes, verdicts, and experimenter decisions. Mirrors the
provenance discipline of the main ASK pipeline.
"""
from __future__ import annotations

import hashlib
import json
import sqlite3
import time
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS ledger (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    ts TEXT NOT NULL,
    module TEXT NOT NULL,
    subject TEXT NOT NULL,
    event TEXT NOT NULL,
    payload_json TEXT NOT NULL,
    payload_sha256 TEXT NOT NULL
);
"""


class AuditLedger:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.conn = sqlite3.connect(self.path)
        self.conn.executescript(SCHEMA)

    def append(self, module: str, subject: str, event: str, payload: dict) -> int:
        payload_json = json.dumps(payload, sort_keys=True, ensure_ascii=False)
        sha = hashlib.sha256(payload_json.encode()).hexdigest()
        cur = self.conn.execute(
            "INSERT INTO ledger (ts, module, subject, event, payload_json, payload_sha256) "
            "VALUES (?, ?, ?, ?, ?, ?)",
            (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
             module, subject, event, payload_json, sha))
        self.conn.commit()
        return cur.lastrowid

    def entries(self, module: str | None = None) -> list[dict]:
        q = "SELECT id, ts, module, subject, event, payload_sha256 FROM ledger"
        args: tuple = ()
        if module:
            q += " WHERE module = ?"
            args = (module,)
        q += " ORDER BY id"
        return [dict(zip(["id", "ts", "module", "subject", "event", "sha"], r))
                for r in self.conn.execute(q, args).fetchall()]

    def close(self):
        self.conn.close()
