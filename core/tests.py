from allauth.account import app_settings as allauth_account_settings
from allauth.account.models import EmailAddress
from allauth.core import context as allauth_context
from allauth.socialaccount.adapter import get_adapter as get_social_adapter
from allauth.socialaccount.internal.flows.login import complete_login
from allauth.socialaccount.models import SocialAccount, SocialLogin
from django.conf import settings
from django.contrib import admin
from django.contrib.auth.models import AnonymousUser
from django.contrib.messages.storage.fallback import FallbackStorage
from django.contrib.sessions.middleware import SessionMiddleware
from django.core import mail
from django.test import Client, RequestFactory, TestCase, override_settings
from django.urls import reverse
from rest_framework.authtoken.models import Token
from rest_framework.throttling import AnonRateThrottle

from analysis.models import AnalysisProject
from core.adapters import AccountAdapter
from core.context_processors import is_google_oauth_configured
from core.models import User


class CustomUserAndAuthTests(TestCase):
    def test_create_user_with_and_without_password(self):
        u1 = User.objects.create_user(email="scientist@lab.org", password="StrongPassword123!")
        self.assertEqual(u1.email, "scientist@lab.org")
        self.assertTrue(u1.check_password("StrongPassword123!"))

        # Passwordless social OAuth user
        u2 = User.objects.create_user(email="oauth@lab.org", password=None)
        self.assertFalse(u2.has_usable_password())

    def test_create_superuser(self):
        admin_user = User.objects.create_superuser(email="admin@lab.org", password="AdminPassword123!")
        self.assertTrue(admin_user.is_staff)
        self.assertTrue(admin_user.is_superuser)

    def test_user_registered_in_admin(self):
        self.assertIn(User, admin.site._registry)

    @override_settings(SOCIALACCOUNT_PROVIDERS={"google": {"SCOPE": ["email"]}})
    def test_login_and_signup_render_without_google_creds(self):
        self.assertFalse(is_google_oauth_configured())
        client = Client()
        resp_login = client.get(reverse("account_login"))
        self.assertEqual(resp_login.status_code, 200)
        self.assertContains(resp_login, 'name="login"')
        self.assertContains(resp_login, 'name="password"')
        self.assertNotContains(resp_login, "Continue with Google")

        resp_signup = client.get(reverse("account_signup"))
        self.assertEqual(resp_signup.status_code, 200)
        self.assertContains(resp_signup, 'name="email"')

    @override_settings(
        SOCIALACCOUNT_PROVIDERS={
            "google": {
                "SCOPE": ["profile", "email"],
                "APP": {"client_id": "test-client-id", "secret": "test-secret", "key": ""},
            }
        }
    )
    def test_login_renders_csrf_post_google_button_when_configured(self):
        self.assertTrue(is_google_oauth_configured())
        client = Client()
        resp = client.get(reverse("account_login"))
        self.assertEqual(resp.status_code, 200)
        self.assertContains(resp, "Continue with Google")
        self.assertContains(resp, 'method="post" action="/accounts/google/login/"')

    def test_guest_projects_claimed_automatically_on_login(self):
        user = User.objects.create_user(email="researcher@uni.edu", password="StrongPassword123!")
        project = AnalysisProject.objects.create(
            user=None,
            title="Guest Sequence",
            input_type="TEXT",
            sequence_type="DNA",
            input_sequence="ATGGCCCTGTGGATGCGCCTCCTGCCCCTG",
            status="COMPLETED",
        )

        client = Client()
        session = client.session
        session["guest_project_ids"] = [str(project.id)]
        session.save()

        logged_in = client.login(username="researcher@uni.edu", password="StrongPassword123!")
        self.assertTrue(logged_in)

        project.refresh_from_db()
        self.assertEqual(project.user_id, user.id)
        self.assertNotIn("guest_project_ids", client.session)


class SecurityAndRateLimitingTests(TestCase):
    def setUp(self):
        self.factory = RequestFactory()

    def test_p0_2_spoofed_xff_does_not_bypass_drf_or_allauth_ip_resolution(self):
        throttle = AnonRateThrottle()
        adapter = AccountAdapter()

        # Two requests from the same real client (203.0.113.5) with different spoofed XFF prefixes
        req_a = self.factory.get(
            "/api/projects/",
            REMOTE_ADDR="172.18.0.2",
            HTTP_X_FORWARDED_FOR="10.0.0.1, 203.0.113.5",
        )
        req_b = self.factory.get(
            "/api/projects/",
            REMOTE_ADDR="172.18.0.2",
            HTTP_X_FORWARDED_FOR="10.0.0.99, 203.0.113.5",
        )

        # DRF BaseThrottle.get_ident with NUM_PROXIES=1 must resolve the rightmost IP
        self.assertEqual(settings.REST_FRAMEWORK["NUM_PROXIES"], 1)
        self.assertEqual(throttle.get_ident(req_a), "203.0.113.5")
        self.assertEqual(throttle.get_ident(req_b), "203.0.113.5")

        # allauth AccountAdapter.get_client_ip must resolve the same IP, ignoring index 0
        self.assertEqual(adapter.get_client_ip(req_a), "203.0.113.5")
        self.assertEqual(adapter.get_client_ip(req_b), "203.0.113.5")

        # Valid X-Real-IP takes precedence over any spoofed XFF chain
        req_real = self.factory.get(
            "/accounts/login/",
            REMOTE_ADDR="172.18.0.2",
            HTTP_X_REAL_IP="198.51.100.42",
            HTTP_X_FORWARDED_FOR="10.0.0.1, 10.0.0.2",
        )
        self.assertEqual(adapter.get_client_ip(req_real), "198.51.100.42")

        # Invalid X-Real-IP and invalid rightmost XFF fall back to REMOTE_ADDR (never index 0)
        req_bad = self.factory.get(
            "/accounts/login/",
            REMOTE_ADDR="198.51.100.99",
            HTTP_X_REAL_IP="not-an-ip",
            HTTP_X_FORWARDED_FOR="10.0.0.1, garbage",
        )
        self.assertEqual(adapter.get_client_ip(req_bad), "198.51.100.99")

        # Explicit allauth rate limits and DRF throttle scopes are configured
        self.assertEqual(allauth_account_settings.RATE_LIMITS["login_failed"], "5/300s/ip,5/300s/key")
        self.assertEqual(allauth_account_settings.RATE_LIMITS["login"], "10/m/ip")
        self.assertEqual(allauth_account_settings.RATE_LIMITS["signup"], "5/m/ip")
        for scope in (
            "anon",
            "user",
            "analyze_anon",
            "analyze_user",
            "status_anon",
            "status_user",
            "export_anon",
            "export_user",
            "token_user",
        ):
            self.assertIn(scope, settings.REST_FRAMEWORK["DEFAULT_THROTTLE_RATES"])

    def _attach_session_and_messages(self, request):
        SessionMiddleware(lambda req: None).process_request(request)
        request.session.save()
        request._messages = FallbackStorage(request)
        return request

    @override_settings(
        SOCIALACCOUNT_PROVIDERS={
            "google": {
                "SCOPE": ["profile", "email"],
                "VERIFIED_EMAIL": True,
                "APP": {"client_id": "test-client-id", "secret": "test-secret", "key": ""},
            }
        }
    )
    def test_p0_3_drf_token_revoked_on_unverified_social_email_auto_connect(self):
        # Attacker pre-registers victim's email unverified and obtains a DRF API token
        victim = User.objects.create_user(email="victim@example.com", password="AttackerPassword123!")
        EmailAddress.objects.create(
            user=victim,
            email="victim@example.com",
            verified=False,
            primary=True,
        )
        attacker_token = Token.objects.create(user=victim)

        # Victim later authenticates via Google OAuth with a verified email
        request = self._attach_session_and_messages(self.factory.get("/accounts/google/login/callback/"))
        request.user = AnonymousUser()
        with allauth_context.request_context(request):
            provider = get_social_adapter().get_provider(request, "google")
            sociallogin = SocialLogin(
                provider=provider,
                user=User(email="victim@example.com"),
                account=SocialAccount(provider="google", uid="google-uid-victim-1"),
                email_addresses=[
                    EmailAddress(email="victim@example.com", verified=True, primary=True),
                ],
            )
            complete_login(request, sociallogin)

        victim.refresh_from_db()
        self.assertFalse(victim.has_usable_password())
        self.assertFalse(Token.objects.filter(key=attacker_token.key).exists())
        self.assertFalse(Token.objects.filter(user=victim).exists())

    @override_settings(
        SOCIALACCOUNT_PROVIDERS={
            "google": {
                "SCOPE": ["profile", "email"],
                "VERIFIED_EMAIL": True,
                "APP": {"client_id": "test-client-id", "secret": "test-secret", "key": ""},
            }
        }
    )
    def test_p0_3_drf_token_preserved_when_local_email_already_verified(self):
        owner = User.objects.create_user(email="verified@example.com", password="OwnerPassword123!")
        EmailAddress.objects.create(
            user=owner,
            email="verified@example.com",
            verified=True,
            primary=True,
        )
        existing_token = Token.objects.create(user=owner)

        request = self._attach_session_and_messages(self.factory.get("/accounts/google/login/callback/"))
        request.user = AnonymousUser()
        with allauth_context.request_context(request):
            provider = get_social_adapter().get_provider(request, "google")
            sociallogin = SocialLogin(
                provider=provider,
                user=User(email="verified@example.com"),
                account=SocialAccount(provider="google", uid="google-uid-owner-1"),
                email_addresses=[
                    EmailAddress(email="verified@example.com", verified=True, primary=True),
                ],
            )
            complete_login(request, sociallogin)

        self.assertTrue(Token.objects.filter(key=existing_token.key, user=owner).exists())

    def test_p1_3_password_reset_post_returns_405_and_sends_no_email(self):
        User.objects.create_user(email="researcher@example.com", password="StrongPassword123!")
        client = Client()

        # GET still renders the honest no-SMTP notice
        get_resp = client.get("/accounts/password/reset/")
        self.assertEqual(get_resp.status_code, 200)
        self.assertContains(get_resp, "Password Reset Emails Are Disabled")

        # POST to reset, done, and key routes must all return 405 with zero emails sent
        for path in (
            "/accounts/password/reset/",
            "/accounts/password/reset/done/",
            "/accounts/password/reset/key/done/",
            "/accounts/password/reset/key/1-set-password/",
        ):
            post_resp = client.post(path, {"email": "researcher@example.com"})
            self.assertEqual(post_resp.status_code, 405, f"Expected 405 for POST {path}")

        self.assertEqual(len(mail.outbox), 0)
