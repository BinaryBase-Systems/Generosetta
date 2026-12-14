"""
Root URL configuration for GeneRosetta 2.0.
"""
from django.contrib import admin
from django.http import HttpResponse
from django.urls import include, path
from drf_spectacular.views import SpectacularAPIView, SpectacularSwaggerView

from analysis.views import docs_page, index, project_detail_page, projects_dashboard


def robots_txt(request):
    content = (
        "User-agent: *\n"
        "Allow: /\n"
        "Disallow: /admin/\n"
        "Disallow: /api/\n"
        "Disallow: /accounts/\n"
    )
    return HttpResponse(content, content_type="text/plain")


urlpatterns = [
    path("admin/", admin.site.urls),
    path("accounts/", include("allauth.urls")),
    path("api/", include("analysis.urls")),
    path("api/schema/", SpectacularAPIView.as_view(), name="api-schema"),
    path("api/docs/", SpectacularSwaggerView.as_view(url_name="api-schema"), name="api-docs"),
    path("docs/", docs_page, name="docs"),
    path("projects/", projects_dashboard, name="projects_dashboard"),
    path("projects/<uuid:project_id>/", project_detail_page, name="project_detail"),
    path("robots.txt", robots_txt, name="robots_txt"),
    path("", index, name="home"),
]
