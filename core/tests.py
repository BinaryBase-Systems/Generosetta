from django.contrib import admin
from django.test import Client, TestCase, override_settings
from django.urls import reverse

from analysis.models import AnalysisProject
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
