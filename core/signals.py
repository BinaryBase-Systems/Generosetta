import logging
from django.contrib.auth.signals import user_logged_in as django_user_logged_in
from django.dispatch import receiver

logger = logging.getLogger(__name__)


def claim_guest_projects(request, user) -> int:
    """
    Attach any Guest Mode AnalysisProject records recorded in the user's session
    to the authenticated user upon login or signup.
    """
    if request is None or user is None or not getattr(user, "is_authenticated", False):
        return 0

    guest_ids = request.session.get("guest_project_ids")
    if not guest_ids:
        return 0

    from analysis.models import AnalysisProject

    updated = AnalysisProject.objects.filter(
        id__in=guest_ids,
        user__isnull=True,
    ).update(user=user)

    if updated:
        logger.info("Claimed %d guest project(s) for user %s", updated, user.email)

    request.session.pop("guest_project_ids", None)
    request.session.modified = True
    return updated


@receiver(django_user_logged_in)
def _on_django_login(sender, request, user, **kwargs):
    claim_guest_projects(request, user)
