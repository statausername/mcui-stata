# Files required for Stata `net install`

Copy `stata.toc` and `mcui_d.pkg` from this folder into the **root** of the
GitHub repository, next to `mcui_d.ado` and `mcui_d.hlp`.

The `.pkg` and `.toc` control files must start with `v 3` (not `v 3.1.0`).
Do not put the two control files in a subfolder.

After committing all four files to the `main` branch, users can install with:

```stata
net install mcui_d, from("https://raw.githubusercontent.com/statausername/mcui-stata/main/") replace
```

Check the installation with:

```stata
which mcui_d
help mcui_d
```

The `from()` URL must point to the raw-content root, not the normal
`github.com/.../blob/...` or `github.com/.../tree/...` web page.
