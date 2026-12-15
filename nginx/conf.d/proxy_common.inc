# Shared reverse-proxy settings for every location that forwards to Django.
proxy_pass $upstream_web;
proxy_set_header Host $host;
# $remote_addr is the real client IP here (restored by the realip module from the
# trusted host-Nginx X-Real-IP). Overwrite both headers with that single value so a
# client-supplied X-Forwarded-For can never reach Django (DRF NUM_PROXIES=1 and the
# allauth adapter both read exactly this value).
proxy_set_header X-Real-IP $remote_addr;
proxy_set_header X-Forwarded-For $remote_addr;
proxy_set_header X-Forwarded-Proto $forwarded_proto;
proxy_redirect off;

# Nginx owns the security headers (security_headers.inc); drop Django's copies
# so browsers never see duplicates.
proxy_hide_header X-Content-Type-Options;
proxy_hide_header X-Frame-Options;
proxy_hide_header Referrer-Policy;
proxy_hide_header Strict-Transport-Security;
proxy_hide_header Content-Security-Policy;
proxy_hide_header Permissions-Policy;
