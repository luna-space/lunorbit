# Security

Report a vulnerability in lunorbit privately, by email to info@lunaspace.eu, not in a public issue: what is affected,
how to reproduce it, and the versions you tried. We acknowledge a report within five working days, agree a date for a
fix and its disclosure with you, and credit you unless you ask us not to.

Fixes go into the latest release; earlier releases are not patched.

lunorbit reads the documents and data files it is given (YAML documents, SPICE kernels, gravity fields, orbit and
tracking files) and writes its results into the directory it is told; `lunorbit-data` downloads public data files
over https from their publishers and checks the fixed ones by their SHA-256. Most reports will be about a reader of a
file from an untrusted source, the Python bindings (`lunorbit._lunorbit`) or the build.
