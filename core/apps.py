from django.apps import AppConfig


class CoreConfig(AppConfig):
    default_auto_field = "django.db.models.BigAutoField"
    name = "core"

    def ready(self):
        # Register auth signals (guest-to-account project claiming)
        from . import signals  # noqa: F401
