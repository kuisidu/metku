# Uniform section drawing

Every section draws itself through one method, defined once in `metku/sections/drawing.py`:

```python
ax = section.draw(ax=None, origin=(0, 0), theta=0.0, *, field=None, show_centroid=False, **style)
```

- **Geometry:** each section only implements `outline()`, returning `OutlinePart`s: closed rings in the section plane [mm] (outer ring first, then holes), a material `kind` (`steel`, `concrete`, `rebar`, `timber`) and a label. `x` is horizontal, `y` vertical; the origin is the mid-depth on the symmetry axis. Rolled I sections include the root radius, RHS/SHS the corner radii (outer `R`, inner `R - T`), CHS is a ring.
- **Rendering:** `draw_parts` paints the parts as `PathPatch`es (holes wound opposite to the outer ring), applies `origin`/`theta` (degrees, counter-clockwise), fits the view and returns the Axes. `**style` accepts matplotlib patch properties for all parts. matplotlib is imported only when a drawing is made.
- **Covered:** `IPE`/`HEA`/..., `RHS`/`SHS`, `CHS`/`CustomCHS`, `WISection`, `WQSection`, `TimberSection`, `CompositeIBeam` (steel + slab, slab classes also expose `outline(y0, width)`), `ConcreteFilledTube` (tube + rebars). `WBSection` has no outline until it is rebuilt from geometry (WP-9); `draw()` raises `NotImplementedError`. Tapered timber sections draw the rectangle `B x H`.
- **Stress overlay hook:** `field` is reserved for a callable `(x, y) -> value` painted over the parts by `drawing._draw_field`; it raises `NotImplementedError` today. Extending it needs no change to the sections. `centroid_offset()` is the same kind of hook for markers (neutral axes can be added alongside).
- **Breaking changes / deprecations:** `draw` no longer calls `plt.show()` or saves `testi plot.png` (WI/WQ/WB), and returns the Axes everywhere. The old keywords `axes=`, `plot_centroid=` and `name=` are accepted with a `DeprecationWarning`. `RHS.draw(axes, theta)` is now `draw(ax, origin, theta)`; pass `theta=` by keyword. `plot_plastic_centroid` was dropped. `WISection.draw_eff` is unchanged.
- **Tests:** `tests/materials_sections_eurocodes/test_section_drawing.py` (Agg): every section type, outline areas against `A`, origin/rotation, style, legacy keywords, the `field` hook.
