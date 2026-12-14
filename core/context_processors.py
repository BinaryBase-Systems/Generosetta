import logging
from django.conf import settings

logger = logging.getLogger(__name__)


def is_google_oauth_configured() -> bool:
    """
    Returns True if Google OAuth credentials are configured either via environment
    variables in SOCIALACCOUNT_PROVIDERS['google']['APP'] or via a Django DB SocialApp.
    """
    provider_cfg = settings.SOCIALACCOUNT_PROVIDERS.get("google", {})
    app_cfg = provider_cfg.get("APP", {})
    if app_cfg.get("client_id") and app_cfg.get("secret"):
        return True

    try:
        from allauth.socialaccount.models import SocialApp

        return SocialApp.objects.filter(provider="google").exists()
    except Exception:
        return False


def auth_context(request):
    """Inject safe feature flags into every template."""
    return {
        "google_oauth_enabled": is_google_oauth_configured(),
        "alphagenome_api_enabled": bool(getattr(settings, "ALPHAGENOME_API_KEY", "")),
    }
