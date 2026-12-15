# Shared security headers (included by every location, because nginx drops
# server-level add_header directives as soon as a location declares its own).
# Not named *.conf on purpose so the stock nginx.conf does not auto-include it.
#
# Nginx is the single owner of these headers: proxied locations hide the
# upstream copies via proxy_hide_header (see proxy_common.inc), so every
# response (Django, /static/, /favicon.ico, nginx-generated 429s) carries each
# header exactly once.
add_header X-Content-Type-Options "nosniff" always;
add_header X-Frame-Options "DENY" always;
add_header Referrer-Policy "strict-origin-when-cross-origin" always;
add_header Permissions-Policy "camera=(), microphone=(), geolocation=(), payment=(), usb=()" always;
# $hsts_header is empty over plain HTTP (add_header skips empty values).
add_header Strict-Transport-Security $hsts_header always;
# CSP allowances (all required by the current UI):
#  - cdn.tailwindcss.com + 'unsafe-inline' style/script: Tailwind Play CDN and inline page scripts
#  - cdn.jsdelivr.net: marked, DOMPurify, 3Dmol, Swagger UI bundle + css
#  - googletagmanager / google-analytics: GA4 gtag
#  - worker-src blob: and img-src blob:/data: : 3Dmol surface workers and PNG export
#  - form-action accounts.google.com: Google OAuth redirect after the POST login form
add_header Content-Security-Policy "default-src 'self'; script-src 'self' 'unsafe-inline' https://cdn.tailwindcss.com https://cdn.jsdelivr.net https://www.googletagmanager.com; style-src 'self' 'unsafe-inline' https://cdn.jsdelivr.net; img-src 'self' data: blob: https://www.googletagmanager.com https://*.google-analytics.com https://*.googletagmanager.com; font-src 'self' data: https://cdn.jsdelivr.net; connect-src 'self' https://www.google-analytics.com https://*.google-analytics.com https://*.analytics.google.com https://*.googletagmanager.com https://stats.g.doubleclick.net; worker-src 'self' blob:; frame-src 'none'; object-src 'none'; base-uri 'self'; form-action 'self' https://accounts.google.com; frame-ancestors 'none'" always;
