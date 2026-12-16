# AGENTS.md

## Environment

- **Conda only.** Never `sudo`, `apt`, `pip install` system-wide, or modify anything outside user-space. 

## Constraints

- **Never auto-install dependencies.** Add to `environment.yml`, seek approval, wait for user.
- **Never make up references or data.** Always verify sources. Document limitations explicitly. If you must guess, explicitly label it as a guess. After verifying a reference, show it to the user and seek approval before including it in the codebase.
- **Never remove any files with command, in-line codes, or scripts.** This includes `rm`, `shutil.rmtree()`, `os.remove()`, `os.unlink()`, `Path.unlink()`, `Path.rmdir()`, or any other deletion mechanism — whether in bash, Python, or any other language. Even if you intend to regenerate the files immediately afterward, deletion is still deletion and is still forbidden. Use overwrite-in-place (`write_text()`, `write()`, `>`) or add-only approaches instead. Seek explicit approval if removal is truly needed.
