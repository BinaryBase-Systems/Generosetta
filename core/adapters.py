"""
Hardened django-allauth account and socialaccount adapters for GeneRosetta.
"""
import ipaddress
import logging

from allauth.account.adapter import DefaultAccountAdapter
from allauth.account.models import EmailAddress
from allauth.socialaccount.adapter import DefaultSocialAccountAdapter
from allauth.socialaccount.providers.base import AuthProcess
from django.conf import settings
from django.core.exceptions import PermissionDenied
from rest_framework.authtoken.models import Token

logger = logging.getLogger(__name__)


def _parse_ip(value: str | None) -> str | None:
    """Validate and normalize an IPv4/IPv6 string, returning None if invalid."""
    if not value:
        return None
    candidate = value.strip()
    if not candidate:
        return None
    try:
        return str(ipaddress.ip_address(candidate))
    except ValueError:
        return None


class AccountAdapter(DefaultAccountAdapter):
    """
    Resolve client IP from trusted reverse-proxy headers without ever trusting
    the spoofable leftmost X-Forwarded-For entry (index 0).
    """

    def get_client_ip(self, request) -> str:
        num_proxies = getattr(settings, "REST_FRAMEWORK", {}).get("NUM_PROXIES", 1)
        if num_proxies is None or num_proxies > 0:
            real_ip = _parse_ip(request.META.get("HTTP_X_REAL_IP"))
            if real_ip:
                return real_ip

            xff = request.META.get("HTTP_X_FORWARDED_FOR", "")
            if xff:
                parts = [part.strip() for part in xff.split(",") if part.strip()]
                if parts:
                    # Read rightmost proxy-appended IP (never spoofable index 0 when
                    # multiple entries exist; container Nginx emits a single trusted IP).
                    idx = -min(num_proxies, len(parts)) if num_proxies else -1
                    rightmost_ip = _parse_ip(parts[idx])
                    if rightmost_ip:
                        return rightmost_ip

        remote_raw = request.META.get("REMOTE_ADDR", "")
        remote_ip = _parse_ip(remote_raw)
        if remote_ip:
            return remote_ip
        raise PermissionDenied(f"Invalid IP address: {remote_raw!r}")


class SocialAccountAdapter(DefaultSocialAccountAdapter):
    """
    Revoke any pre-existing DRF API Token whenever an unverified local account
    is authenticated/auto-connected via social email authentication. Mirrors
    allauth's wipe_password() boundary to prevent pre-account-takeover token
    persistence.
    """

    def pre_social_login(self, request, sociallogin) -> None:
        super().pre_social_login(request, sociallogin)

        if sociallogin.state.get("process") == AuthProcess.CONNECT:
            return

        auth_email = getattr(sociallogin, "_did_authenticate_by_email", None)
        user = getattr(sociallogin, "user", None)
        if not auth_email or user is None or user.pk is None:
            return

        try:
            address = EmailAddress.objects.get_for_user(user, auth_email)
        except EmailAddress.DoesNotExist:
            address = None

        if address and address.verified:
            return

        deleted, _ = Token.objects.filter(user=user).delete()
        if deleted:
            logger.info(
                "Revoked pre-existing DRF API token for unverified local user_id=%s during social email authentication.",
                user.pk,
            )
