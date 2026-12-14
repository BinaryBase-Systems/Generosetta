"""
Root URL configuration for GeneRosetta.
"""
from pathlib import Path

from django.conf import settings
from django.contrib import admin
from django.http import HttpResponse
from django.urls import include, path
from drf_spectacular.views import SpectacularAPIView, SpectacularSwaggerView

from analysis.views import docs_page, index, project_detail_page, projects_dashboard


def robots_txt(request):
    content = (
        "User-agent: *\n"
        "Allow: /\n"
        "Allow: /api/docs/\n"
        "Allow: /accounts/login/\n"
        "Allow: /accounts/signup/\n"
        "Disallow: /admin/\n"
        "Disallow: /api/\n"
        "Disallow: /accounts/\n"
    )
    return HttpResponse(content, content_type="text/plain")


def favicon_ico(request):
    candidates = [
        Path(settings.BASE_DIR) / "static" / "img" / "favicon.ico",
        Path(settings.STATIC_ROOT) / "img" / "favicon.ico",
    ]
    for path_candidate in candidates:
        if path_candidate.is_file():
            response = HttpResponse(path_candidate.read_bytes(), content_type="image/x-icon")
            response["Cache-Control"] = "public, max-age=604800"
            return response
    return HttpResponse(status=404)


urlpatterns = [
    path("admin/", admin.site.urls),
    path("accounts/", include("allauth.urls")),
    path("api/", include("analysis.urls")),
    path("api/schema/", SpectacularAPIView.as_view(), name="api-schema"),
    path("api/docs/", SpectacularSwaggerView.as_view(url_name="api-schema"), name="api-docs"),
    path("docs/", docs_page, name="docs"),
    path("projects/", projects_dashboard, name="projects_dashboard"),
    path("projects/<uuid:project_id>/", project_detail_page, name="project_detail"),
    path("favicon.ico", favicon_ico, name="favicon_ico"),
    path("robots.txt", robots_txt, name="robots_txt"),
    path("", index, name="home"),
]
