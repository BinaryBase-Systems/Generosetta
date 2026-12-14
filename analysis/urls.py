from django.urls import path

from .views import (
    AnalyzeView,
    APITokenView,
    HealthCheckView,
    ProjectDetailAPIView,
    ProjectExportView,
    ProjectListView,
    ProjectStatusView,
)

urlpatterns = [
    path("analyze/", AnalyzeView.as_view(), name="analyze"),
    path("status/<uuid:project_id>/", ProjectStatusView.as_view(), name="status"),
    path("projects/", ProjectListView.as_view(), name="api_project_list"),
    path("projects/<uuid:project_id>/", ProjectDetailAPIView.as_view(), name="api_project_detail"),
    path("projects/<uuid:project_id>/export/<str:fmt>/", ProjectExportView.as_view(), name="api_project_export"),
    path("token/", APITokenView.as_view(), name="api_token"),
    path("health/", HealthCheckView.as_view(), name="api_health"),
]
