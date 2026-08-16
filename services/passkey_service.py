"""Server-side WebAuthn/passkey option generation and credential persistence.

Biometric information never reaches this service. Browsers send only public-key
credentials and signed assertions after their platform authenticator verifies the user.
Access is strictly gated to a maximum of 3 authorized researchers.
"""

import hashlib
import json
import os
import sqlite3
import urllib.parse
from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Optional

try:
    from webauthn import (
        generate_authentication_options,
        generate_registration_options,
        options_to_json,
        verify_authentication_response,
        verify_registration_response,
    )
    from webauthn.helpers import base64url_to_bytes, bytes_to_base64url
    from webauthn.helpers.structs import (
        AuthenticatorAttachment,
        AuthenticatorSelectionCriteria,
        PublicKeyCredentialDescriptor,
        ResidentKeyRequirement,
        UserVerificationRequirement,
    )
    HAS_WEBAUTHN = True
except ImportError:
    HAS_WEBAUTHN = False
    generate_authentication_options = None  # type: ignore
    generate_registration_options = None  # type: ignore
    options_to_json = None  # type: ignore
    verify_authentication_response = None  # type: ignore
    verify_registration_response = None  # type: ignore
    base64url_to_bytes = None  # type: ignore
    bytes_to_base64url = None  # type: ignore


MAX_AUTHORIZED_PASSKEYS = 3


class PasskeyError(Exception):
    """An expected WebAuthn or credential-storage error safe to show to a user."""


@dataclass(frozen=True)
class StoredCredential:
    credential_id: bytes
    public_key: bytes
    sign_count: int
    user_name: str
    slot_number: int
    person_name: str
    created_at: str
    last_used_at: Optional[str]


class PasskeyService:
    def __init__(self, database_path: str, rp_id: str, rp_name: str, origins: Iterable[str]) -> None:
        self.database_path = database_path
        self.rp_id = rp_id
        self.rp_name = rp_name
        self.origins = {origin.rstrip("/") for origin in origins if origin.strip()}
        os.makedirs(os.path.dirname(database_path), exist_ok=True)
        self._initialize_database()

    def _connection(self) -> sqlite3.Connection:
        connection = sqlite3.connect(self.database_path)
        connection.row_factory = sqlite3.Row
        return connection

    def _initialize_database(self) -> None:
        with self._connection() as connection:
            connection.execute(
                """
                CREATE TABLE IF NOT EXISTS passkeys (
                    credential_id BLOB PRIMARY KEY,
                    user_name TEXT NOT NULL,
                    public_key BLOB NOT NULL,
                    sign_count INTEGER NOT NULL DEFAULT 0,
                    slot_number INTEGER DEFAULT 1,
                    person_name TEXT DEFAULT 'Authorized Researcher',
                    created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
                    last_used_at TEXT
                )
                """
            )
            # Ensure new columns exist if upgraded from older schema
            cursor = connection.execute("PRAGMA table_info(passkeys)")
            columns = {row["name"] for row in cursor.fetchall()}
            if "slot_number" not in columns:
                connection.execute("ALTER TABLE passkeys ADD COLUMN slot_number INTEGER DEFAULT 1")
            if "person_name" not in columns:
                connection.execute("ALTER TABLE passkeys ADD COLUMN person_name TEXT DEFAULT 'Authorized Researcher'")

            connection.execute("CREATE INDEX IF NOT EXISTS idx_passkeys_user ON passkeys(user_name)")
            connection.execute("CREATE INDEX IF NOT EXISTS idx_passkeys_slot ON passkeys(slot_number)")

    @staticmethod
    def _user_id(user_name: str) -> bytes:
        return hashlib.sha256(user_name.encode("utf-8")).digest()

    @staticmethod
    def _json_options(options: Any) -> Dict[str, Any]:
        return json.loads(options_to_json(options))

    def get_slots_status(self) -> List[Dict[str, Any]]:
        with self._connection() as connection:
            rows = connection.execute(
                "SELECT credential_id, user_name, slot_number, person_name, created_at, last_used_at FROM passkeys ORDER BY slot_number ASC"
            ).fetchall()

        occupied_by_slot: Dict[int, sqlite3.Row] = {}
        for row in rows:
            slot = row["slot_number"] or 1
            occupied_by_slot[slot] = row

        slots_status: List[Dict[str, Any]] = []
        for slot in range(1, MAX_AUTHORIZED_PASSKEYS + 1):
            if slot in occupied_by_slot:
                row = occupied_by_slot[slot]
                raw_id = bytes(row["credential_id"])
                id_str = bytes_to_base64url(raw_id) if bytes_to_base64url else raw_id.hex()
                slots_status.append({
                    "slot": slot,
                    "occupied": True,
                    "person_name": row["person_name"] or f"Researcher {slot}",
                    "user_name": row["user_name"],
                    "credential_id": id_str,
                    "created_at": row["created_at"],
                    "last_used_at": row["last_used_at"],
                })
            else:
                slots_status.append({
                    "slot": slot,
                    "occupied": False,
                    "person_name": f"Slot #{slot} Available",
                })
        return slots_status

    def total_passkeys_count(self) -> int:
        with self._connection() as connection:
            row = connection.execute("SELECT COUNT(*) as count FROM passkeys").fetchone()
            return int(row["count"]) if row else 0

    def next_available_slot(self) -> int:
        with self._connection() as connection:
            used_slots = {
                int(row["slot_number"])
                for row in connection.execute("SELECT slot_number FROM passkeys").fetchall()
                if row["slot_number"] is not None
            }
        for slot in range(1, MAX_AUTHORIZED_PASSKEYS + 1):
            if slot not in used_slots:
                return slot
        raise PasskeyError(f"All {MAX_AUTHORIZED_PASSKEYS} authorized biometric slots are currently occupied.")

    def registration_options(self, user_name: str, challenge: bytes, rp_id: Optional[str] = None) -> Dict[str, Any]:
        count = self.total_passkeys_count()
        if count >= MAX_AUTHORIZED_PASSKEYS:
            raise PasskeyError(f"Maximum capacity of {MAX_AUTHORIZED_PASSKEYS} authorized fingerprints reached. Remove an existing slot before enrolling a new person.")

        target_rp_id = rp_id or self.rp_id
        existing = self._credentials_for_user(user_name)
        options = generate_registration_options(
            rp_id=target_rp_id,
            rp_name=self.rp_name,
            user_id=self._user_id(user_name),
            user_name=user_name,
            user_display_name=user_name,
            challenge=challenge,
            exclude_credentials=[
                PublicKeyCredentialDescriptor(id=credential.credential_id) for credential in existing
            ],
            authenticator_selection=AuthenticatorSelectionCriteria(
                authenticator_attachment=AuthenticatorAttachment.PLATFORM,
                resident_key=ResidentKeyRequirement.REQUIRED,
                user_verification=UserVerificationRequirement.REQUIRED,
            ),
        )
        return self._json_options(options)

    def authentication_options(self, challenge: bytes, rp_id: Optional[str] = None) -> Dict[str, Any]:
        target_rp_id = rp_id or self.rp_id
        options = generate_authentication_options(
            rp_id=target_rp_id,
            challenge=challenge,
            user_verification=UserVerificationRequirement.REQUIRED,
        )
        return self._json_options(options)

    def verify_registration(
        self,
        user_name: str,
        credential: Dict[str, Any],
        challenge: bytes,
        origin: str,
        rp_id: Optional[str] = None,
        person_name: Optional[str] = None,
        slot_number: Optional[int] = None,
    ) -> Dict[str, Any]:
        target_rp_id = rp_id or self.rp_id
        self._validate_origin(origin, target_rp_id)

        target_slot = slot_number if (slot_number and 1 <= slot_number <= MAX_AUTHORIZED_PASSKEYS) else self.next_available_slot()
        assigned_name = (person_name or "").strip() or f"Researcher {target_slot}"

        verification = verify_registration_response(
            credential=credential,
            expected_challenge=challenge,
            expected_rp_id=target_rp_id,
            expected_origin=origin,
            require_user_verification=True,
        )

        with self._connection() as connection:
            connection.execute(
                """
                INSERT INTO passkeys (credential_id, user_name, public_key, sign_count, slot_number, person_name)
                VALUES (?, ?, ?, ?, ?, ?)
                ON CONFLICT(credential_id) DO UPDATE SET
                    user_name = excluded.user_name,
                    public_key = excluded.public_key,
                    sign_count = excluded.sign_count,
                    slot_number = excluded.slot_number,
                    person_name = excluded.person_name
                """,
                (
                    bytes(verification.credential_id),
                    user_name,
                    bytes(verification.credential_public_key),
                    verification.sign_count,
                    target_slot,
                    assigned_name,
                ),
            )

        return {
            "slot": target_slot,
            "person_name": assigned_name,
            "total_enrolled": self.total_passkeys_count(),
        }

    def verify_authentication(
        self, credential: Dict[str, Any], challenge: bytes, origin: str, rp_id: Optional[str] = None
    ) -> Dict[str, Any]:
        target_rp_id = rp_id or self.rp_id
        self._validate_origin(origin, target_rp_id)
        credential_id = base64url_to_bytes(credential.get("rawId", ""))
        stored = self._credential_by_id(credential_id)
        if stored is None:
            raise PasskeyError("This fingerprint is not registered as one of the 3 authorized researchers.")
        verification = verify_authentication_response(
            credential=credential,
            expected_challenge=challenge,
            expected_rp_id=target_rp_id,
            expected_origin=origin,
            credential_public_key=stored.public_key,
            credential_current_sign_count=stored.sign_count,
            require_user_verification=True,
        )
        with self._connection() as connection:
            connection.execute(
                "UPDATE passkeys SET sign_count = ?, last_used_at = CURRENT_TIMESTAMP WHERE credential_id = ?",
                (verification.new_sign_count, stored.credential_id),
            )
        return {
            "user_name": stored.user_name,
            "person_name": stored.person_name,
            "slot_number": stored.slot_number,
        }

    def delete_passkey(self, credential_id_b64: str) -> None:
        credential_id = base64url_to_bytes(credential_id_b64)
        with self._connection() as connection:
            connection.execute("DELETE FROM passkeys WHERE credential_id = ?", (credential_id,))

    def has_passkey(self, user_name: str) -> bool:
        return bool(self._credentials_for_user(user_name))

    def _validate_origin(self, origin: str, rp_id: Optional[str] = None) -> None:
        normalized = origin.rstrip("/")
        if normalized in self.origins:
            return
        parsed = urllib.parse.urlparse(normalized)
        hostname = parsed.hostname or ""
        effective_rp = rp_id or self.rp_id
        if (
            hostname in ("localhost", "127.0.0.1")
            or hostname.endswith(".onrender.com")
            or hostname.endswith(".vercel.app")
            or hostname.endswith(".molevia.ai")
            or (effective_rp and (hostname == effective_rp or hostname.endswith(f".{effective_rp}")))
        ):
            return
        raise PasskeyError(f"Website origin '{normalized}' is not authorized to use Molevia passkeys.")

    def _credentials_for_user(self, user_name: str) -> list[StoredCredential]:
        with self._connection() as connection:
            rows = connection.execute(
                "SELECT credential_id, public_key, sign_count, user_name, slot_number, person_name, created_at, last_used_at FROM passkeys WHERE user_name = ?",
                (user_name,),
            ).fetchall()
        return [self._stored_credential(row) for row in rows]

    def _credential_by_id(self, credential_id: bytes) -> Optional[StoredCredential]:
        with self._connection() as connection:
            row = connection.execute(
                "SELECT credential_id, public_key, sign_count, user_name, slot_number, person_name, created_at, last_used_at FROM passkeys WHERE credential_id = ?",
                (credential_id,),
            ).fetchone()
        return self._stored_credential(row) if row else None

    @staticmethod
    def _stored_credential(row: sqlite3.Row) -> StoredCredential:
        return StoredCredential(
            credential_id=bytes(row["credential_id"]),
            public_key=bytes(row["public_key"]),
            sign_count=int(row["sign_count"]),
            user_name=str(row["user_name"]),
            slot_number=int(row["slot_number"]) if row["slot_number"] is not None else 1,
            person_name=str(row["person_name"]) if row["person_name"] is not None else "Authorized Researcher",
            created_at=str(row["created_at"]),
            last_used_at=str(row["last_used_at"]) if row["last_used_at"] is not None else None,
        )
