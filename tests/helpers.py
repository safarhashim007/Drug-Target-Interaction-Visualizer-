"""Browser-equivalent CSRF bootstrap and login for existing functional tests."""

from flask.testing import FlaskClient


class CsrfClient(FlaskClient):
    def open(self, *args, **kwargs):
        if kwargs.get("method", "GET").upper() not in {"GET", "HEAD", "OPTIONS"}:
            response = super().open("/api/v1/auth/session", method="GET")
            headers = dict(kwargs.get("headers") or {})
            headers.setdefault("X-CSRF-Token", response.get_json()["csrf_token"])
            kwargs["headers"] = headers
        return super().open(*args, **kwargs)


def authenticated_test_client(application):
    client = application.test_client()
    response = client.post(
        "/api/v1/auth/login",
        json={
            "username": application.config["AUTH_DEMO_USERNAME"],
            "password": application.config["AUTH_DEMO_PASSWORD"],
        },
    )
    assert response.status_code == 200
    return client
