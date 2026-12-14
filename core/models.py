from django.contrib.auth.models import AbstractUser
from django.db import models

from .managers import CustomUserManager


class User(AbstractUser):
    username = None  # Username field disabled
    email = models.EmailField("email address", unique=True)
    google_id = models.CharField(max_length=255, blank=True, null=True)
    institution = models.CharField(max_length=255, blank=True, null=True)

    USERNAME_FIELD = "email"
    REQUIRED_FIELDS = []  # Email & Password are required by default

    objects = CustomUserManager()  # type: ignore # Links manager

    @property
    def display_name(self) -> str:
        full = self.get_full_name().strip()
        if full:
            return full
        local = self.email.split("@", 1)[0]
        cleaned = local.replace(".", " ").replace("_", " ").replace("-", " ").strip()
        return cleaned.title() if cleaned else self.email

    @property
    def initials(self) -> str:
        parts = [p for p in self.display_name.split() if p]
        if len(parts) >= 2:
            return (parts[0][0] + parts[-1][0]).upper()
        return self.display_name[:2].upper() if self.display_name else "GR"

    def __str__(self):
        return self.email
