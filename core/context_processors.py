import logging
from django.conf import settings
from django.templatetags.static import static

logger = logging.getLogger(__name__)

CANONICAL_ORIGIN = "https://generosetta.binarybase.systems"

ROUTE_OG_META = {
    "home": {
        "title": "GeneRosetta | Bioinformatics Workbench by BinaryBase Systems",
        "og_title": "GeneRosetta: From Raw Sequence to Biological Story",
        "description": (
            "Translate DNA, RNA, proteins, VCFs, HGVS variants, and gene IDs into 3D structures, "
            "domain tracks, QuickGO ontologies, HPA expression, and AlphaGenome briefs."
        ),
        "image_static": "img/og/home.png",
        "image_alt": "GeneRosetta Bioinformatics Workbench: From Raw Sequence to Biological Story, open-sourced by BinaryBase Systems.",
        "og_type": "website",
    },
    "docs": {
        "title": "Docs & Field Guide | GeneRosetta",
        "og_title": "How to Use GeneRosetta: Docs & Field Guide",
        "description": (
            "Plain-English guide to GeneRosetta inputs, pipeline stages, 3D pLDDT scores, "
            "domain tracks, clinical variant metrics, accounts, and REST API limits."
        ),
        "image_static": "img/og/docs.png",
        "image_alt": "GeneRosetta Documentation and Field Guide covering supported formats, pipeline stages, glossary, and REST API.",
        "og_type": "website",
    },
    "api-docs": {
        "title": "Interactive REST API (Swagger) | GeneRosetta",
        "og_title": "GeneRosetta Interactive REST API & OpenAPI 3.0 Reference",
        "description": (
            "Programmatic OpenAPI 3.0 documentation for GeneRosetta. Submit sequences, poll Celery "
            "analysis jobs, inspect schemas, and export JSON, CSV, or PDB payloads."
        ),
        "image_static": "img/og/api-docs.png",
        "image_alt": "GeneRosetta Interactive REST API and OpenAPI 3.0 Swagger Reference by BinaryBase Systems.",
        "og_type": "website",
    },
    "account_login": {
        "title": "Sign In | GeneRosetta",
        "og_title": "Sign In to GeneRosetta",
        "description": (
            "Sign in to GeneRosetta with email or Google to access saved sequence analyses, "
            "3D protein dossiers, shareable permalinks, and personal REST API tokens."
        ),
        "image_static": "img/og/login.png",
        "image_alt": "Sign In to GeneRosetta via Google OAuth2 or Email and Password.",
        "og_type": "website",
    },
    "account_signup": {
        "title": "Create Account | GeneRosetta",
        "og_title": "Create Your GeneRosetta Research Workspace",
        "description": (
            "Create a free GeneRosetta account to save bioinformatics pipelines, migrate guest "
            "session runs automatically, share reports, and unlock 90 req/hr API access."
        ),
        "image_static": "img/og/signup.png",
        "image_alt": "Create your free open-source GeneRosetta Research Workspace by BinaryBase Systems.",
        "og_type": "website",
    },
    "account_reset_password": {
        "title": "Password Reset Unavailable | GeneRosetta",
        "og_title": "Password Reset Unavailable | GeneRosetta",
        "description": (
            "Automated password-reset emails are not enabled on this GeneRosetta instance. "
            "Continue with Google Sign-In or Guest Mode with no account required."
        ),
        "image_static": "img/og/login.png",
        "image_alt": "Sign In to GeneRosetta via Google OAuth2 or Guest Mode.",
        "og_type": "website",
    },
    "projects_dashboard": {
        "title": "Research Workspace | GeneRosetta",
        "og_title": "GeneRosetta Research Workspace & Saved Analyses",
        "description": (
            "Browse saved sequence analyses, inspect 3D AlphaFold and PDB structures, explore "
            "domain maps and variant impact scores, and manage shareable project links."
        ),
        "image_static": "img/og/projects.png",
        "image_alt": "GeneRosetta Research Workspace for saved bioinformatics analyses and shared 3D dossiers.",
        "og_type": "website",
    },
    "project_detail": {
        "title": "Analysis Report | GeneRosetta",
        "og_title": "GeneRosetta Bioinformatics Analysis Dossier",
        "description": (
            "Explore a multi-database GeneRosetta biological dossier uniting 3D structure modeling, "
            "InterPro domains, QuickGO ontologies, HPA tissue expression, and variant annotations."
        ),
        "image_static": "img/og/projects.png",
        "image_alt": "GeneRosetta Bioinformatics Analysis Dossier open-sourced by BinaryBase Systems.",
        "og_type": "website",
    },
}


def build_og_meta(request, route_key: str | None = None, overrides: dict | None = None) -> dict:
    """Build complete, zero-dangling OpenGraph and Twitter Card metadata for any route."""
    if route_key is None:
        resolver_match = getattr(request, "resolver_match", None)
        route_key = resolver_match.url_name if resolver_match else "home"

    base = dict(ROUTE_OG_META.get(route_key or "home", ROUTE_OG_META["home"]))
    if overrides:
        base.update({k: v for k, v in overrides.items() if v is not None})

    path = getattr(request, "path", "/") or "/"
    canonical_url = f"{CANONICAL_ORIGIN}{path}"
    image_url = f"{CANONICAL_ORIGIN}{static(base['image_static'])}"
    logo_url = f"{CANONICAL_ORIGIN}{static('img/favicon-192x192.png')}"

    return {
        "title": base["title"],
        "og_title": base["og_title"],
        "description": base["description"],
        "og_type": base.get("og_type", "website"),
        "site_name": "GeneRosetta",
        "locale": "en_US",
        "domain": "generosetta.binarybase.systems",
        "url": canonical_url,
        "logo_url": logo_url,
        "image_url": image_url,
        "image_type": "image/png",
        "image_width": "1200",
        "image_height": "630",
        "image_alt": base["image_alt"],
        "twitter_card": "summary_large_image",
    }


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
    """Inject safe feature flags and complete OpenGraph metadata into every template."""
    return {
        "google_oauth_enabled": is_google_oauth_configured(),
        "alphagenome_api_enabled": bool(getattr(settings, "ALPHAGENOME_API_KEY", "")),
        "og_meta": build_og_meta(request),
    }
