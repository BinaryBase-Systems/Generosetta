"""
Django settings for GeneRosetta 2.0.
"""
import os
import sys
from pathlib import Path

import dj_database_url  # type: ignore
from django.core.exceptions import ImproperlyConfigured
from dotenv import load_dotenv

BASE_DIR = Path(__file__).resolve().parent.parent

# Load .env when present (local dev / VPS)
env_path = BASE_DIR / ".env"
if env_path.exists():
    load_dotenv(env_path)


def _env_bool(name: str, default: bool = False) -> bool:
    val = os.getenv(name)
    if val is None:
        return default
    return val.strip().lower() in ("true", "1", "yes", "on")


TESTING = "test" in sys.argv or "pytest" in sys.modules
DEBUG = _env_bool("DEBUG", default=False)

SECRET_KEY = os.getenv("SECRET_KEY", "").strip()
if not SECRET_KEY:
    if DEBUG or TESTING:
        SECRET_KEY = "django-insecure-generosetta-local-dev-only-key-change-in-prod"
    else:
        raise ImproperlyConfigured(
            "SECRET_KEY environment variable must be set when DEBUG is False."
        )

# Hosts & CSRF
_raw_hosts = os.getenv("ALLOWED_HOSTS", "127.0.0.1,localhost,generosetta.binarybase.systems")
ALLOWED_HOSTS = [h.strip() for h in _raw_hosts.split(",") if h.strip()]
for _local_host in ("127.0.0.1", "localhost"):
    if _local_host not in ALLOWED_HOSTS:
        ALLOWED_HOSTS.append(_local_host)

DOMAIN_NAME = os.getenv("DOMAIN_NAME", "generosetta.binarybase.systems" if not DEBUG and not TESTING else "").strip().rstrip("/")
if DOMAIN_NAME:
    _domain_host = DOMAIN_NAME.replace("https://", "").replace("http://", "").split(":")[0]
    if _domain_host and _domain_host not in ALLOWED_HOSTS:
        ALLOWED_HOSTS.append(_domain_host)

CSRF_TRUSTED_ORIGINS = [
    origin.strip()
    for origin in os.getenv("CSRF_TRUSTED_ORIGINS", "").split(",")
    if origin.strip()
]
if DOMAIN_NAME:
    clean_domain = DOMAIN_NAME.replace("https://", "").replace("http://", "")
    https_origin = f"https://{clean_domain}"
    if https_origin not in CSRF_TRUSTED_ORIGINS:
        CSRF_TRUSTED_ORIGINS.append(https_origin)
    if DEBUG:
        http_origin = f"http://{clean_domain}"
        if http_origin not in CSRF_TRUSTED_ORIGINS:
            CSRF_TRUSTED_ORIGINS.append(http_origin)


# Application definition
INSTALLED_APPS = [
    "django.contrib.admin",
    "django.contrib.auth",
    "django.contrib.contenttypes",
    "django.contrib.sessions",
    "django.contrib.messages",
    "django.contrib.staticfiles",
    "django.contrib.sites",
    # Third-party
    "rest_framework",
    "rest_framework.authtoken",
    "drf_spectacular",
    # Local apps
    "core.apps.CoreConfig",
    "analysis.apps.AnalysisConfig",
    # Allauth
    "allauth",
    "allauth.account",
    "allauth.socialaccount",
    "allauth.socialaccount.providers.google",
]

SITE_ID = int(os.getenv("SITE_ID", "1"))

MIDDLEWARE = [
    "django.middleware.security.SecurityMiddleware",
    "whitenoise.middleware.WhiteNoiseMiddleware",
    "django.contrib.sessions.middleware.SessionMiddleware",
    "django.middleware.common.CommonMiddleware",
    "django.middleware.csrf.CsrfViewMiddleware",
    "django.contrib.auth.middleware.AuthenticationMiddleware",
    "django.contrib.messages.middleware.MessageMiddleware",
    "django.middleware.clickjacking.XFrameOptionsMiddleware",
    "allauth.account.middleware.AccountMiddleware",
]

AUTHENTICATION_BACKENDS = [
    "django.contrib.auth.backends.ModelBackend",
    "allauth.account.auth_backends.AuthenticationBackend",
]

ROOT_URLCONF = "config.urls"

TEMPLATES = [
    {
        "BACKEND": "django.template.backends.django.DjangoTemplates",
        "DIRS": [BASE_DIR / "templates"],
        "APP_DIRS": True,
        "OPTIONS": {
            "context_processors": [
                "django.template.context_processors.request",
                "django.contrib.auth.context_processors.auth",
                "django.contrib.messages.context_processors.messages",
                "core.context_processors.auth_context",
            ],
        },
    },
]

WSGI_APPLICATION = "config.wsgi.application"


# Database
USE_SQLITE = _env_bool("USE_SQLITE", default=False) or (
    TESTING and not _env_bool("FORCE_POSTGRES_TESTS", default=False)
)

if USE_SQLITE:
    DATABASES = {
        "default": {
            "ENGINE": "django.db.backends.sqlite3",
            "NAME": BASE_DIR / "db.sqlite3",
        }
    }
else:
    db_user = os.getenv("POSTGRES_USER", "postgres")
    db_password = os.getenv("POSTGRES_PASSWORD", "password")
    db_host = os.getenv("POSTGRES_HOST", "db")
    db_name = os.getenv("POSTGRES_DB", os.getenv("DB_NAME", "generosetta_db"))
    db_port = os.getenv("POSTGRES_PORT", "5432")
    default_db_url = f"postgres://{db_user}:{db_password}@{db_host}:{db_port}/{db_name}"
    DATABASES = {
        "default": dj_database_url.config(
            default=default_db_url,
            conn_max_age=600,
        )
    }


# Caching (Redis in prod/Docker, LocMem in local quickstart / tests)
REDIS_CACHE_URL = os.getenv("REDIS_CACHE_URL", "").strip()
if REDIS_CACHE_URL and not TESTING:
    CACHES = {
        "default": {
            "BACKEND": "django.core.cache.backends.redis.RedisCache",
            "LOCATION": REDIS_CACHE_URL,
            "TIMEOUT": 3600,
        }
    }
else:
    CACHES = {
        "default": {
            "BACKEND": "django.core.cache.backends.locmem.LocMemCache",
            "LOCATION": "generosetta-local-cache",
            "TIMEOUT": 3600,
        }
    }


# Custom User & Password validation
AUTH_USER_MODEL = "core.User"

AUTH_PASSWORD_VALIDATORS = [
    {"NAME": "django.contrib.auth.password_validation.UserAttributeSimilarityValidator"},
    {"NAME": "django.contrib.auth.password_validation.MinimumLengthValidator"},
    {"NAME": "django.contrib.auth.password_validation.CommonPasswordValidator"},
    {"NAME": "django.contrib.auth.password_validation.NumericPasswordValidator"},
]


# Django REST Framework & OpenAPI
REST_FRAMEWORK = {
    "DEFAULT_AUTHENTICATION_CLASSES": [
        "rest_framework.authentication.SessionAuthentication",
        "rest_framework.authentication.TokenAuthentication",
    ],
    "NUM_PROXIES": int(os.getenv("DRF_NUM_PROXIES", "1")),
    "DEFAULT_THROTTLE_CLASSES": [
        "rest_framework.throttling.AnonRateThrottle",
        "rest_framework.throttling.UserRateThrottle",
    ],
    "DEFAULT_THROTTLE_RATES": {
        "anon": os.getenv("DRF_THROTTLE_ANON", "120/hour"),
        "user": os.getenv("DRF_THROTTLE_USER", "600/hour"),
        "analyze_anon": os.getenv("DRF_THROTTLE_ANALYZE_ANON", "15/hour"),
        "analyze_user": os.getenv("DRF_THROTTLE_ANALYZE_USER", "90/hour"),
        "status_anon": os.getenv("DRF_THROTTLE_STATUS_ANON", "600/hour"),
        "status_user": os.getenv("DRF_THROTTLE_STATUS_USER", "2400/hour"),
        "export_anon": os.getenv("DRF_THROTTLE_EXPORT_ANON", "60/hour"),
        "export_user": os.getenv("DRF_THROTTLE_EXPORT_USER", "300/hour"),
        "token_user": os.getenv("DRF_THROTTLE_TOKEN_USER", "20/hour"),
    },
    "DEFAULT_SCHEMA_CLASS": "drf_spectacular.openapi.AutoSchema",
}

SPECTACULAR_SETTINGS = {
    "TITLE": "GeneRosetta Bioinformatics API",
    "DESCRIPTION": (
        "Open-sourced by BinaryBase Systems (https://generosetta.binarybase.systems). "
        "Programmatic REST API for sequence analysis, ORF translation, reference-aligned "
        "variant calling, structural prediction (AlphaFold DB / RCSB PDB / ESMFold), and "
        "multi-database biological synthesis (UniProt, QuickGO, Human Protein Atlas, "
        "Ensembl VEP, ClinVar, gnomAD, InterPro, STRING, and AlphaGenome)."
    ),
    "VERSION": "2.0.0",
    "SERVE_INCLUDE_SCHEMA": False,
    "SWAGGER_UI_FAVICON_HREF": "/static/img/generosetta-logo.svg",
}


# Celery
CELERY_BROKER_URL = os.getenv("CELERY_BROKER_URL", "redis://localhost:6379/0")
CELERY_RESULT_BACKEND = os.getenv("CELERY_RESULT_BACKEND", "redis://localhost:6379/0")
CELERY_ACCEPT_CONTENT = ["json"]
CELERY_TASK_SERIALIZER = "json"
CELERY_RESULT_SERIALIZER = "json"
CELERY_TASK_ACKS_LATE = True
CELERY_WORKER_PREFETCH_MULTIPLIER = 1
CELERY_TASK_SOFT_TIME_LIMIT = int(os.getenv("CELERY_TASK_SOFT_TIME_LIMIT", "240"))
CELERY_TASK_TIME_LIMIT = int(os.getenv("CELERY_TASK_TIME_LIMIT", "300"))
CELERY_TASK_ALWAYS_EAGER = _env_bool("CELERY_TASK_ALWAYS_EAGER", default=TESTING)
CELERY_TASK_EAGER_PROPAGATES = TESTING


# External Bioinformatics APIs
NCBI_EMAIL = os.getenv("NCBI_EMAIL", "hello@binarybase.systems").strip()
NCBI_API_KEY = os.getenv("NCBI_API_KEY", "").strip()
ALPHAGENOME_API_KEY = os.getenv("ALPHAGENOME_API_KEY", "").strip()


# Internationalization
LANGUAGE_CODE = "en-us"
TIME_ZONE = "UTC"
USE_I18N = True
USE_TZ = True


# Static files
STATIC_URL = "/static/"
STATIC_ROOT = BASE_DIR / "staticfiles"
STATICFILES_DIRS = [BASE_DIR / "static"] if (BASE_DIR / "static").exists() else []

if not DEBUG and not TESTING:
    STORAGES = {
        "default": {"BACKEND": "django.core.files.storage.FileSystemStorage"},
        "staticfiles": {
            "BACKEND": "whitenoise.storage.CompressedStaticFilesStorage",
        },
    }

DEFAULT_AUTO_FIELD = "django.db.models.BigAutoField"


# Email: default to dummy backend in production so verification/reset tokens
# are never printed to container stdout when no SMTP server is configured.
_default_email_backend = (
    "django.core.mail.backends.dummy.EmailBackend"
    if (not DEBUG and not TESTING)
    else "django.core.mail.backends.console.EmailBackend"
)
EMAIL_BACKEND = os.getenv("EMAIL_BACKEND", "").strip() or _default_email_backend


# django-allauth 65.x Configuration (Email/Password + Google OAuth + Guest Mode)
ACCOUNT_ADAPTER = "core.adapters.AccountAdapter"
ACCOUNT_RATE_LIMITS = {
    "login_failed": os.getenv("ALLAUTH_RATE_LOGIN_FAILED", "5/300s/ip,5/300s/key"),
    "login": os.getenv("ALLAUTH_RATE_LOGIN", "10/m/ip"),
    "signup": os.getenv("ALLAUTH_RATE_SIGNUP", "5/m/ip"),
}
ACCOUNT_USER_MODEL_USERNAME_FIELD = None
ACCOUNT_LOGIN_METHODS = {"email"}
ACCOUNT_SIGNUP_FIELDS = ["email*"]
ACCOUNT_UNIQUE_EMAIL = True
ACCOUNT_EMAIL_VERIFICATION = os.getenv("ACCOUNT_EMAIL_VERIFICATION", "optional")
ACCOUNT_DEFAULT_HTTP_PROTOCOL = "https" if (not DEBUG and not TESTING) else "http"
ACCOUNT_LOGOUT_ON_GET = False

LOGIN_REDIRECT_URL = "/"
LOGOUT_REDIRECT_URL = "/"

# Social Auth: Google OAuth2
SOCIALACCOUNT_ADAPTER = "core.adapters.SocialAccountAdapter"
SOCIALACCOUNT_LOGIN_ON_GET = False  # Enforces CSRF-protected POST button
SOCIALACCOUNT_AUTO_SIGNUP = True
SOCIALACCOUNT_EMAIL_AUTHENTICATION = True
SOCIALACCOUNT_EMAIL_AUTHENTICATION_AUTO_CONNECT = True

GOOGLE_OAUTH_CLIENT_ID = os.getenv("GOOGLE_OAUTH_CLIENT_ID", "").strip()
GOOGLE_OAUTH_CLIENT_SECRET = os.getenv("GOOGLE_OAUTH_CLIENT_SECRET", "").strip()

_google_provider_cfg: dict = {
    "SCOPE": ["profile", "email"],
    "AUTH_PARAMS": {"access_type": "online"},
    "OAUTH_PKCE_ENABLED": True,
    "VERIFIED_EMAIL": True,
}
if GOOGLE_OAUTH_CLIENT_ID and GOOGLE_OAUTH_CLIENT_SECRET:
    _google_provider_cfg["APP"] = {
        "client_id": GOOGLE_OAUTH_CLIENT_ID,
        "secret": GOOGLE_OAUTH_CLIENT_SECRET,
        "key": "",
    }

SOCIALACCOUNT_PROVIDERS = {
    "google": _google_provider_cfg,
}


# Security Headers
SECURE_CONTENT_TYPE_NOSNIFF = True
SECURE_REFERRER_POLICY = "strict-origin-when-cross-origin"
X_FRAME_OPTIONS = "DENY"

if not DEBUG and not TESTING:
    SECURE_PROXY_SSL_HEADER = ("HTTP_X_FORWARDED_PROTO", "https")
    SECURE_SSL_REDIRECT = _env_bool("SECURE_SSL_REDIRECT", default=True)
    SECURE_REDIRECT_EXEMPT = [r"^api/health/$"]
    SESSION_COOKIE_SECURE = True
    CSRF_COOKIE_SECURE = True
    SECURE_HSTS_SECONDS = 31536000
    SECURE_HSTS_INCLUDE_SUBDOMAINS = True
    SECURE_HSTS_PRELOAD = True
else:
    SECURE_SSL_REDIRECT = False
    SECURE_REDIRECT_EXEMPT = []
    SESSION_COOKIE_SECURE = False
    CSRF_COOKIE_SECURE = False


# Structured Logging (stdout for Docker / systemd)
LOGGING = {
    "version": 1,
    "disable_existing_loggers": False,
    "formatters": {
        "verbose": {
            "format": "[{asctime}] {levelname} {name}: {message}",
            "style": "{",
        },
    },
    "handlers": {
        "console": {
            "class": "logging.StreamHandler",
            "formatter": "verbose",
        },
    },
    "root": {
        "handlers": ["console"],
        "level": os.getenv("DJANGO_LOG_LEVEL", "INFO"),
    },
    "loggers": {
        "analysis": {"handlers": ["console"], "level": "INFO", "propagate": False},
        "core": {"handlers": ["console"], "level": "INFO", "propagate": False},
        "django.request": {"handlers": ["console"], "level": "WARNING", "propagate": False},
    },
}
