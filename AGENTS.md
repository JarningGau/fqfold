- Automatically update documentation after modifying source code
- After modifying source code, run `bash scripts/publish-dist.sh` to publish versioned binaries to `dist/`. See the README for the toolchain setup.

## Version management

- Treat `[workspace.package].version` in the root `Cargo.toml` as the single source of truth for the FQFold release version (`fqfold --version` and `dist/fqfold-v<VERSION>-x86_64-linux` both derive from it).
- Keep `pixi.toml` `[workspace].version` identical to the Cargo workspace version whenever either changes.
- Bump the version for user-visible changes before publishing dist binaries. Follow SemVer while the project is pre-1.0: patch for bug fixes, minor for compatible features/behavior changes, major only for intentional breaking changes (CLI, archive format, or restore compatibility).
- Do not bump the version unless FQFold source code was modified. Changes that do not touch FQFold code (docs, benchmarks, figures, scripts, rules, and other non-source files) keep the current version.
- Do not rewrite or delete already published `dist/fqfold-v*` binaries for a released version; bump the version instead and publish a new artifact.
- After any version bump, append a dated entry to [`docs/VERSIONS.md`](docs/VERSIONS.md), update docs that hard-code the version string (for example README verification examples), and run `bash scripts/publish-dist.sh`.
