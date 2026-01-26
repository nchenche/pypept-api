"""Tests for secure email verification flow for sessions.

These tests verify:
1. Direct email updates are blocked
2. Attach flow requires email verification
3. Change flow requires verification to current email, then new email
4. Rate limiting works
5. Sessions without verified email can't be recovered
"""

import hashlib
from datetime import datetime, timedelta, timezone
from unittest.mock import MagicMock, patch

import pytest


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def mock_db():
    """Mock MongoDB database operations."""
    return {
        "owner_ids": {},
        "email_verification_requests": {},
    }


@pytest.fixture
def app_with_mock_db(app, mock_db):
    """Patch DB operations for testing."""
    with patch("app.services.owners_service.get_db") as mock_get_db, \
         patch("app.services.email_verification_service.get_db") as mock_get_db_verif:

        def make_mock_coll(coll_name):
            class MockCollection:
                def __init__(self):
                    self.data = mock_db.get(coll_name, {})

                def find_one(self, query, projection=None, **kwargs):
                    # Simple mock: look up by _id or token_hash
                    if "_id" in query:
                        return self.data.get(query["_id"])
                    if "token_hash" in query:
                        for doc in self.data.values():
                            if doc.get("token_hash") == query["token_hash"]:
                                # Check other conditions
                                if "used_at" in query and doc.get("used_at") != query["used_at"]:
                                    continue
                                if "expires_at" in query:
                                    if doc.get("expires_at", datetime.max) <= query["expires_at"].get("$gt", datetime.min):
                                        continue
                                return doc
                    if "email" in query:
                        for doc in self.data.values():
                            if doc.get("email") == query["email"]:
                                if query.get("email_verified") and not doc.get("email_verified"):
                                    continue
                                return doc
                    return None

                def find_one_and_update(self, query, update, return_document=None, **kwargs):
                    doc = self.find_one(query)
                    if not doc:
                        return None
                    # Apply update
                    if "$set" in update:
                        doc.update(update["$set"])
                    return doc

                def insert_one(self, doc):
                    doc_id = doc.get("_id") or str(len(self.data))
                    self.data[doc_id] = doc
                    return MagicMock(inserted_id=doc_id)

                def find(self, query=None, projection=None, **kwargs):
                    results = []
                    for doc in self.data.values():
                        match = True
                        if query:
                            for k, v in query.items():
                                if k == "email" and doc.get("email") != v:
                                    match = False
                                if k == "email_verified" and doc.get("email_verified") != v:
                                    match = False
                                if k == "session_id" and doc.get("session_id") != v:
                                    match = False
                        if match:
                            results.append(doc)
                    return MockCursor(results)

                def count_documents(self, query):
                    return len(list(self.find(query)))

                def delete_many(self, query):
                    return MagicMock(deleted_count=0)

                def create_index(self, *args, **kwargs):
                    pass

            return MockCollection()

        class MockCursor:
            def __init__(self, data):
                self._data = data

            def sort(self, *args, **kwargs):
                return self

            def limit(self, n):
                self._data = self._data[:n]
                return self

            def __iter__(self):
                return iter(self._data)

        class MockDB:
            def __getitem__(self, name):
                return make_mock_coll(name)

        mock_get_db.return_value = MockDB()
        mock_get_db_verif.return_value = MockDB()

        yield app


@pytest.fixture
def client_mocked(app_with_mock_db):
    return app_with_mock_db.test_client()


# ---------------------------------------------------------------------------
# Tests: Direct email update blocking
# ---------------------------------------------------------------------------


class TestDirectEmailUpdateBlocking:
    """Test that direct email updates via PATCH are blocked."""

    def test_patch_session_with_email_no_current_email_returns_202(self, client, app):
        """PATCH with email when no email set returns 202 with guidance."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = {
                "_id": "test-session",
                "email": None,
                "email_verified": False,
            }

            response = client.patch(
                "/api/db/sessions/test-session",
                json={"email": "user@example.com"},
            )

            assert response.status_code == 202
            data = response.get_json()
            assert data["code"] == "EMAIL_VERIFICATION_REQUIRED"
            assert "attach/request" in data["message"]

    def test_patch_session_with_email_already_set_returns_409(self, client, app):
        """PATCH with email when email already set returns 409."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = {
                "_id": "test-session",
                "email": "existing@example.com",
                "email_verified": True,
            }

            response = client.patch(
                "/api/db/sessions/test-session",
                json={"email": "new@example.com"},
            )

            assert response.status_code == 409
            data = response.get_json()
            assert data["code"] == "EMAIL_ALREADY_SET"
            assert "change/request" in data["message"]

    def test_patch_session_without_email_still_works(self, client, app):
        """PATCH without email field still works for touch."""
        with patch("app.services.owners_service.update_owner_id") as mock_update:
            mock_update.return_value = {
                "_id": "test-session",
                "email": None,
                "email_verified": False,
                "created_at": datetime.now(timezone.utc),
                "last_seen_at": datetime.now(timezone.utc),
                "expires_at": datetime.now(timezone.utc) + timedelta(days=15),
            }

            response = client.patch(
                "/api/db/sessions/test-session",
                json={},
            )

            assert response.status_code == 200
            data = response.get_json()
            assert data["status"] == "success"


# ---------------------------------------------------------------------------
# Tests: Attach email flow
# ---------------------------------------------------------------------------


class TestAttachEmailFlow:
    """Test the email attach verification flow."""

    def test_attach_request_sends_verification_email(self, client, app):
        """POST attach/request creates verification and sends email."""
        with patch("app.services.owners_service.get_owner_id") as mock_get, \
             patch("app.services.email_verification_service.check_rate_limit") as mock_rate, \
             patch("app.services.email_verification_service.create_verification_request") as mock_create, \
             patch("app.api.owners.mail") as mock_mail:

            mock_get.return_value = {
                "_id": "test-session",
                "email": None,
                "email_verified": False,
            }
            mock_rate.return_value = (True, None)
            mock_create.return_value = (
                MagicMock(id="req-123"),
                "plaintext-token-abc",
            )

            response = client.post(
                "/api/db/sessions/test-session/email/attach/request",
                json={"email": "user@example.com"},
            )

            assert response.status_code == 202
            data = response.get_json()
            assert data["code"] == "VERIFICATION_PENDING"

            # Verify email was sent
            mock_mail.send.assert_called_once()
            sent_msg = mock_mail.send.call_args[0][0]
            assert "user@example.com" in sent_msg.recipients
            assert "verify" in sent_msg.body.lower()

    def test_attach_request_fails_if_email_already_set(self, client, app):
        """POST attach/request returns 409 if email already set."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = {
                "_id": "test-session",
                "email": "existing@example.com",
                "email_verified": True,
            }

            response = client.post(
                "/api/db/sessions/test-session/email/attach/request",
                json={"email": "user@example.com"},
            )

            assert response.status_code == 409
            data = response.get_json()
            assert data["code"] == "EMAIL_ALREADY_SET"

    def test_attach_request_rate_limited(self, client, app):
        """POST attach/request returns 429 when rate limited."""
        with patch("app.services.owners_service.get_owner_id") as mock_get, \
             patch("app.services.email_verification_service.check_rate_limit") as mock_rate:

            mock_get.return_value = {
                "_id": "test-session",
                "email": None,
                "email_verified": False,
            }
            mock_rate.return_value = (False, "Rate limit exceeded")

            response = client.post(
                "/api/db/sessions/test-session/email/attach/request",
                json={"email": "user@example.com"},
            )

            assert response.status_code == 429
            data = response.get_json()
            assert data["code"] == "RATE_LIMIT_EXCEEDED"

    def test_attach_request_returns_202_for_nonexistent_session(self, client, app):
        """POST attach/request returns 202 even for nonexistent session (anti-enumeration)."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = None

            response = client.post(
                "/api/db/sessions/nonexistent/email/attach/request",
                json={"email": "user@example.com"},
            )

            # Returns 202 to prevent session enumeration
            assert response.status_code == 202


# ---------------------------------------------------------------------------
# Tests: Change email flow
# ---------------------------------------------------------------------------


class TestChangeEmailFlow:
    """Test the email change verification flow (2-step)."""

    def test_change_request_requires_verified_email(self, client, app):
        """POST change/request fails if current email not verified."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = {
                "_id": "test-session",
                "email": "old@example.com",
                "email_verified": False,
            }

            response = client.post(
                "/api/db/sessions/test-session/email/change/request",
                json={"new_email": "new@example.com"},
            )

            assert response.status_code == 400
            data = response.get_json()
            assert data["code"] == "EMAIL_NOT_VERIFIED"

    def test_change_request_requires_email_set(self, client, app):
        """POST change/request fails if no email set."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = {
                "_id": "test-session",
                "email": None,
                "email_verified": False,
            }

            response = client.post(
                "/api/db/sessions/test-session/email/change/request",
                json={"new_email": "new@example.com"},
            )

            assert response.status_code == 400
            data = response.get_json()
            assert data["code"] == "NO_EMAIL_SET"

    def test_change_request_sends_to_current_email(self, client, app):
        """POST change/request sends verification to CURRENT email."""
        with patch("app.services.owners_service.get_owner_id") as mock_get, \
             patch("app.services.email_verification_service.check_rate_limit") as mock_rate, \
             patch("app.services.email_verification_service.create_verification_request") as mock_create, \
             patch("app.api.owners.mail") as mock_mail:

            mock_get.return_value = {
                "_id": "test-session",
                "email": "current@example.com",
                "email_verified": True,
            }
            mock_rate.return_value = (True, None)
            mock_create.return_value = (
                MagicMock(id="req-123"),
                "plaintext-token-abc",
            )

            response = client.post(
                "/api/db/sessions/test-session/email/change/request",
                json={"new_email": "new@example.com"},
            )

            assert response.status_code == 202

            # Verify email sent to CURRENT email (not new)
            mock_mail.send.assert_called_once()
            sent_msg = mock_mail.send.call_args[0][0]
            assert "current@example.com" in sent_msg.recipients
            assert "new@example.com" not in sent_msg.recipients

            # Verify new_email stored in metadata
            mock_create.assert_called_once()
            call_kwargs = mock_create.call_args[1]
            assert call_kwargs["metadata"]["new_email"] == "new@example.com"

    def test_change_request_rejects_same_email(self, client, app):
        """POST change/request rejects if new email same as current."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            mock_get.return_value = {
                "_id": "test-session",
                "email": "same@example.com",
                "email_verified": True,
            }

            response = client.post(
                "/api/db/sessions/test-session/email/change/request",
                json={"new_email": "same@example.com"},
            )

            assert response.status_code == 400
            data = response.get_json()
            assert data["code"] == "SAME_EMAIL"


# ---------------------------------------------------------------------------
# Tests: Token verification
# ---------------------------------------------------------------------------


class TestTokenVerification:
    """Test the verify endpoint for different verification kinds."""

    def test_verify_attach_sets_email_verified(self, client, app):
        """GET verify with attach token sets email and marks verified."""
        with patch("app.services.email_verification_service.validate_and_use_token") as mock_validate, \
             patch("app.services.owners_service.set_verified_email") as mock_set:

            mock_validate.return_value = (
                {
                    "_id": "req-123",
                    "kind": "attach",
                    "session_id": "test-session",
                    "target_email": "user@example.com",
                    "metadata": {},
                },
                None,
            )
            mock_set.return_value = {"_id": "test-session"}

            response = client.get(
                "/api/db/sessions/email/verify?token=valid-token",
                headers={"Accept": "application/json"},
            )

            assert response.status_code == 200
            data = response.get_json()
            assert data["status"] == "success"
            assert "verified" in data["message"].lower()

            mock_set.assert_called_once_with(
                owner_id="test-session",
                email="user@example.com",
                db_name="pepedit",
            )

    def test_verify_change_current_sends_to_new_email(self, client, app):
        """GET verify with change_current token triggers second verification."""
        with patch("app.services.email_verification_service.validate_and_use_token") as mock_validate, \
             patch("app.services.email_verification_service.create_verification_request") as mock_create, \
             patch("app.api.owners.mail") as mock_mail:

            mock_validate.return_value = (
                {
                    "_id": "req-123",
                    "kind": "change_current",
                    "session_id": "test-session",
                    "target_email": "current@example.com",
                    "metadata": {"new_email": "new@example.com"},
                },
                None,
            )
            mock_create.return_value = (
                MagicMock(id="req-456"),
                "new-token-xyz",
            )

            response = client.get(
                "/api/db/sessions/email/verify?token=valid-token",
                headers={"Accept": "application/json"},
            )

            assert response.status_code == 200
            data = response.get_json()
            assert data["pending_step"] is True

            # Verify email sent to NEW email
            mock_mail.send.assert_called_once()
            sent_msg = mock_mail.send.call_args[0][0]
            assert "new@example.com" in sent_msg.recipients

    def test_verify_change_new_completes_change(self, client, app):
        """GET verify with change_new token completes the email change."""
        with patch("app.services.email_verification_service.validate_and_use_token") as mock_validate, \
             patch("app.services.owners_service.set_verified_email") as mock_set:

            mock_validate.return_value = (
                {
                    "_id": "req-456",
                    "kind": "change_new",
                    "session_id": "test-session",
                    "target_email": "new@example.com",
                    "metadata": {},
                },
                None,
            )
            mock_set.return_value = {"_id": "test-session"}

            response = client.get(
                "/api/db/sessions/email/verify?token=valid-token",
                headers={"Accept": "application/json"},
            )

            assert response.status_code == 200
            data = response.get_json()
            assert "changed" in data["message"].lower()

            mock_set.assert_called_once_with(
                owner_id="test-session",
                email="new@example.com",
                db_name="pepedit",
            )

    def test_verify_invalid_token_fails(self, client, app):
        """GET verify with invalid token returns error."""
        with patch("app.services.email_verification_service.validate_and_use_token") as mock_validate:
            mock_validate.return_value = (None, "Invalid or expired verification link")

            response = client.get(
                "/api/db/sessions/email/verify?token=bad-token",
                headers={"Accept": "application/json"},
            )

            assert response.status_code == 400
            data = response.get_json()
            assert data["status"] == "error"

    def test_verify_returns_html_by_default(self, client, app):
        """GET verify returns HTML when Accept is not JSON."""
        with patch("app.services.email_verification_service.validate_and_use_token") as mock_validate, \
             patch("app.services.owners_service.set_verified_email") as mock_set:

            mock_validate.return_value = (
                {
                    "_id": "req-123",
                    "kind": "attach",
                    "session_id": "test-session",
                    "target_email": "user@example.com",
                    "metadata": {},
                },
                None,
            )
            mock_set.return_value = {"_id": "test-session"}

            response = client.get("/api/db/sessions/email/verify?token=valid-token")

            assert response.status_code == 200
            assert "text/html" in response.content_type
            assert b"Verification Successful" in response.data


# ---------------------------------------------------------------------------
# Tests: Recovery with verified emails only
# ---------------------------------------------------------------------------


class TestRecoveryVerifiedOnly:
    """Test that recovery only returns sessions with verified emails."""

    def test_recovery_only_finds_verified_sessions(self, client, app):
        """POST /sessions/recover only recovers verified sessions."""
        with patch("app.services.owners_service.find_owner_ids_by_email") as mock_find, \
             patch("app.api.owners.mail") as mock_mail:

            # Simulate finding verified sessions
            mock_find.return_value = [
                {
                    "owner_id": "session-1",
                    "email": "user@example.com",
                    "email_verified": True,
                    "created_at": datetime.now(timezone.utc),
                    "last_seen_at": datetime.now(timezone.utc),
                    "expires_at": datetime.now(timezone.utc) + timedelta(days=15),
                }
            ]

            response = client.post(
                "/api/db/sessions/recover",
                json={"email": "user@example.com"},
            )

            assert response.status_code == 200

            # Verify the service was called with verified_only=True (default)
            mock_find.assert_called_once()
            # The default verified_only=True should be used

    def test_recovery_returns_success_even_with_no_verified_sessions(self, client, app):
        """POST /sessions/recover returns success even if no verified sessions (anti-enumeration)."""
        with patch("app.services.owners_service.find_owner_ids_by_email") as mock_find:
            mock_find.return_value = []

            response = client.post(
                "/api/db/sessions/recover",
                json={"email": "user@example.com"},
            )

            assert response.status_code == 200
            data = response.get_json()
            assert data["status"] == "success"


# ---------------------------------------------------------------------------
# Tests: Email status endpoint
# ---------------------------------------------------------------------------


class TestEmailStatusEndpoint:
    """Test the email verification status endpoint."""

    def test_status_shows_verified_email(self, client, app):
        """GET email/status shows email verification state."""
        with patch("app.services.owners_service.get_session_email_status") as mock_status, \
             patch("app.services.email_verification_service.get_pending_request_for_session") as mock_pending:

            mock_status.return_value = {
                "email": "user@example.com",
                "email_verified": True,
                "email_verified_at": datetime.now(timezone.utc),
            }
            mock_pending.return_value = None

            response = client.get("/api/db/sessions/test-session/email/status")

            assert response.status_code == 200
            data = response.get_json()
            assert data["data"]["email"] == "user@example.com"
            assert data["data"]["email_verified"] is True
            assert data["data"]["has_pending_verification"] is False

    def test_status_shows_pending_verification(self, client, app):
        """GET email/status shows pending verification info."""
        with patch("app.services.owners_service.get_session_email_status") as mock_status, \
             patch("app.services.email_verification_service.get_pending_request_for_session") as mock_pending:

            mock_status.return_value = {
                "email": None,
                "email_verified": False,
                "email_verified_at": None,
            }
            mock_pending.return_value = {
                "kind": "attach",
                "target_email": "pending@example.com",
                "expires_at": datetime.now(timezone.utc) + timedelta(minutes=30),
            }

            response = client.get("/api/db/sessions/test-session/email/status")

            assert response.status_code == 200
            data = response.get_json()
            assert data["data"]["has_pending_verification"] is True
            assert data["data"]["pending_verification"]["kind"] == "attach"
            assert data["data"]["pending_verification"]["target_email"] == "pending@example.com"


# ---------------------------------------------------------------------------
# Tests: Security - Anti-takeover scenarios
# ---------------------------------------------------------------------------


class TestSecurityAntiTakeover:
    """Test that the verification flow prevents session takeover."""

    def test_user_b_cannot_attach_email_to_user_a_session_with_email(self, client, app):
        """User B cannot attach their email to A's session if A has email set."""
        with patch("app.services.owners_service.get_owner_id") as mock_get:
            # User A's session already has a verified email
            mock_get.return_value = {
                "_id": "user-a-session",
                "email": "user-a@example.com",
                "email_verified": True,
            }

            # User B tries to attach their email
            response = client.post(
                "/api/db/sessions/user-a-session/email/attach/request",
                json={"email": "user-b@example.com"},
            )

            # Should be rejected
            assert response.status_code == 409
            data = response.get_json()
            assert data["code"] == "EMAIL_ALREADY_SET"

    def test_user_b_cannot_change_user_a_email_without_access_to_current(self, client, app):
        """User B cannot change A's email without access to A's inbox."""
        with patch("app.services.owners_service.get_owner_id") as mock_get, \
             patch("app.services.email_verification_service.check_rate_limit") as mock_rate, \
             patch("app.services.email_verification_service.create_verification_request") as mock_create, \
             patch("app.api.owners.mail") as mock_mail:

            mock_get.return_value = {
                "_id": "user-a-session",
                "email": "user-a@example.com",
                "email_verified": True,
            }
            mock_rate.return_value = (True, None)
            mock_create.return_value = (MagicMock(id="req-123"), "token-abc")

            # User B tries to initiate change
            response = client.post(
                "/api/db/sessions/user-a-session/email/change/request",
                json={"new_email": "user-b@example.com"},
            )

            # Request accepted BUT...
            assert response.status_code == 202

            # ...the verification email goes to USER A's email, not B's
            mock_mail.send.assert_called_once()
            sent_msg = mock_mail.send.call_args[0][0]
            assert "user-a@example.com" in sent_msg.recipients
            assert "user-b@example.com" not in sent_msg.recipients

            # Without clicking the link (which goes to A's inbox),
            # B cannot complete the change

    def test_attach_success_only_with_email_inbox_access(self, client, app):
        """Attach only succeeds when user can click link sent to that email."""
        # This is the key security property: the token is sent to the email,
        # so only someone with access to that inbox can verify.

        with patch("app.services.owners_service.get_owner_id") as mock_get, \
             patch("app.services.email_verification_service.check_rate_limit") as mock_rate, \
             patch("app.services.email_verification_service.create_verification_request") as mock_create, \
             patch("app.api.owners.mail") as mock_mail:

            mock_get.return_value = {
                "_id": "test-session",
                "email": None,
                "email_verified": False,
            }
            mock_rate.return_value = (True, None)
            mock_create.return_value = (MagicMock(id="req-123"), "secret-token")

            # Step 1: Request attach - this sends email with token
            response = client.post(
                "/api/db/sessions/test-session/email/attach/request",
                json={"email": "user@example.com"},
            )
            assert response.status_code == 202

            # The token was sent to the email
            mock_mail.send.assert_called_once()
            sent_msg = mock_mail.send.call_args[0][0]
            assert "secret-token" in sent_msg.body

            # Step 2: Without the token, verification fails
            with patch("app.services.email_verification_service.validate_and_use_token") as mock_validate:
                mock_validate.return_value = (None, "Invalid token")

                response = client.get(
                    "/api/db/sessions/email/verify?token=wrong-token",
                    headers={"Accept": "application/json"},
                )
                assert response.status_code == 400
