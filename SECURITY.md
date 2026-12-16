# Security Policy

The d-SEAMS maintainers take security vulnerabilities in the Python bindings (`pydseamslib`) seriously.

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for security vulnerabilities.

Instead, report vulnerabilities privately through either:

- **GitHub Security Advisories (preferred):** https://github.com/d-SEAMS/PydSEAMSlib/security/advisories/new
- **Email:** `rgoswami@ieee.org`

Include as much of the following as you can:

- Affected repository, version/tag (`vX.Y.Z`), or commit SHA
- Clear reproduction steps or a minimal proof of concept
- Observed impact and any suggested mitigation

## Response Targets

- **Acknowledgment:** within **2 business days**
- **Initial triage and severity assessment:** within **5 business days**
- **Critical / High vulnerabilities:** patched, documented in `CHANGELOG.md`, and released as a top priority
- **Medium / Low vulnerabilities:** scheduled into the next maintenance release

## Supported Versions

Security fixes are released on the latest `vX.Y.Z` tag on `main`. Please upgrade to the latest release before reporting issues already addressed in `CHANGELOG.md`.

## Safe Harbor

Good-faith security research that avoids degrading service availability, exfiltrating other users' data, or violating privacy will not face legal action from the d-SEAMS maintainers.
