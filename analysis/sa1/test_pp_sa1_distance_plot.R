library(tidyverse)
library(scales)

# ── Assumed input ──────────────────────────────────────────────────────────────
# sa1_wentworth: tibble with columns
#   polling_place  : character or factor, polling place name/id
#   sa1            : character or factor, SA1 code
#   distance       : numeric, metres between SA1 centroid and polling place
#   p              : numeric, share of polling place turnout from this SA1 (sums to 1 per PP)
#
# Also assumed: pp_order and sa1_order vectors giving the geographic sort order
# (from your PCA-on-coordinates step). If you don't have these yet, the code
# below includes a fallback that sorts by mean distance.
# ──────────────────────────────────────────────────────────────────────────────

# ── 1. Sort orders ─────────────────────────────────────────────────────────────
# Replace these with your PCA-derived geographic orderings when available.

# Polling place order: by geographic PC1 (or fallback: mean distance, ascending)
pp_order <- sa1_wentworth |>
  mutate(distance = as.numeric(distance_m)) |>
  group_by(pp_nm) |>
  summarise(mean_dist = mean(distance), .groups = "drop") |>
  arrange(mean_dist) |>
  pull(pp_nm)

# SA1 order: primary = modal (nearest) polling place index, secondary = distance
sa1_order <- sa1_wentworth |>
    mutate(distance = as.numeric(distance_m)) |>
  group_by(SA1) |>
  slice_min(distance, n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(pp_rank = match(pp_nm, pp_order)) |>
  arrange(pp_rank, distance) |>
  pull(SA1)

# ── 2. Factorise with geographic ordering ──────────────────────────────────────
dat <- sa1_wentworth |>
  mutate(
    distance = as.numeric(distance_m),
    polling_place = factor(pp_nm, levels = pp_order),
    SA1           = factor(SA1,           levels = sa1_order),
    pp_idx        = as.integer(polling_place),
    sa1_idx       = as.integer(SA1),
    # distance colour transform: compress dynamic range
    # most variation should be visible in 0-5km; cap at 25km
    dist_km       = pmin(distance / 1000, 25)
  )

# ── 3. Colour scale ────────────────────────────────────────────────────────────
# Teal (near) → amber → crimson (far), matching the JS prototype
dist_palette <- c(
  "0"  = "#00b4a0",
  "2"  = "#50c060",
  "5"  = "#dca000",
  "10" = "#dc5000",
  "25" = "#b41428"
)

# ── 4. Normalise bar heights ───────────────────────────────────────────────────
# Each bar height = p (share of PP vote). Scale so the tallest bar fills the
# cell. We use ymin/ymax within each integer row.
# Row i occupies [i-1, i] on the y axis; bar grows downward from the top.
# ymax = pp_idx (top of row), ymin = pp_idx - p / max(p) * 0.92 (leaving a
# small gap between rows)

max_p <- max(dat$p)

dat <- dat |>
  mutate(
    ymax = pp_idx,
    ymin = pp_idx - (p / max_p) * 0.92,   # 0.92 leaves a 0.08 gap between rows
    xmin = sa1_idx - 0.9,
    xmax = sa1_idx
  )

# ── 5. Marginal: local vs distant fraction per PP ─────────────────────────────
LOCAL_THRESH_M <- 2000  # 2 km threshold for "local"

pp_marginal <- dat |>
  group_by(polling_place, pp_idx) |>
  summarise(
    local_frac = sum(p[distance < LOCAL_THRESH_M]),
    .groups = "drop"
  ) |>
  mutate(distant_frac = 1 - local_frac)

n_sa1 <- nlevels(dat$SA1)
margin_x_start <- n_sa1 + 2   # small gap after matrix
margin_width   <- 15           # columns wide

pp_marginal_long <- pp_marginal |>
  transmute(
    pp_idx,
    polling_place,
    local_frac,
    distant_frac,
    # local bar
    xmin_l = margin_x_start,
    xmax_l = margin_x_start + local_frac * margin_width,
    # distant bar
    xmin_d = margin_x_start + local_frac * margin_width,
    xmax_d = margin_x_start + margin_width,
    ymin   = pp_idx - 0.85,
    ymax   = pp_idx
  )

# ── 6. Build plot ──────────────────────────────────────────────────────────────
n_pp  <- nlevels(dat$polling_place)

# Y axis tick positions + labels (every 5th PP)
y_ticks <- seq(5, n_pp, by = 5)
y_labels <- levels(dat$polling_place)[y_ticks]

p_plot <- ggplot() +

  # ── Matrix cells ──
  geom_rect(
    data = dat,
    aes(xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax,
        fill = dist_km),
    colour = NA
  ) +

  # ── Marginal: local (green) ──
  geom_rect(
    data = pp_marginal_long,
    aes(xmin = xmin_l, xmax = xmax_l,
        ymin = ymin,   ymax = ymax),
    fill = "#1a5a3a", alpha = 0.85, colour = NA
  ) +

  # ── Marginal: distant (red) ──
  geom_rect(
    data = pp_marginal_long,
    aes(xmin = xmin_d, xmax = xmax_d,
        ymin = ymin,   ymax = ymax),
    fill = "#6a2020", alpha = 0.75, colour = NA
  ) +

  # ── Marginal % label (every 5th row) ──
  geom_text(
    data = pp_marginal_long |> filter(pp_idx %% 5 == 0),
    aes(
      x = margin_x_start + margin_width + 0.5,
      y = pp_idx - 0.42,
      label = paste0(round(local_frac * 100), "%")
    ),
    hjust = 0, size = 2.2, colour = "#6a7a8a", family = "mono"
  ) +

  # ── Marginal header ──
  annotate("text",
    x = margin_x_start + margin_width / 2,
    y = n_pp + 1.2,
    label = "% local",
    size = 2.5, colour = "#5a6a7a", hjust = 0.5, family = "mono"
  ) +
  annotate("segment",
    x = margin_x_start, xend = margin_x_start + margin_width,
    y = n_pp + 0.7,     yend = n_pp + 0.7,
    colour = "#2a2f3a", linewidth = 0.3
  ) +

  # ── Horizontal grid lines every 5 PPs ──
  geom_hline(
    yintercept = seq(5, n_pp, by = 5),
    colour = "#1a1f2a", linewidth = 0.3
  ) +

  # ── Colour scale ──
  scale_fill_gradientn(
    colours = unname(dist_palette),
    values  = scales::rescale(as.numeric(names(dist_palette))),
    limits  = c(0, 25),
    name    = "Distance (km)",
    breaks  = c(0, 5, 10, 20),
    labels  = c("0", "5", "10", "20+"),
    guide   = guide_colorbar(
      barwidth  = unit(80, "pt"),
      barheight = unit(6,  "pt"),
      title.position = "top",
      title.hjust    = 0
    )
  ) +

  # ── Axes ──
  scale_x_continuous(
    expand = expansion(add = c(0.5, 1)),
    breaks = NULL,
    name   = glue::glue("SA1s (N={n_sa1}), sorted by nearest polling place →")
  ) +
  scale_y_continuous(
    breaks = y_ticks,
    labels = y_labels,
    expand = expansion(add = c(0.5, 1.5)),
    name   = NULL
  ) +

  # ── Theme ──
  theme_minimal(base_family = "mono", base_size = 9) +
  theme(
    panel.grid         = element_blank(),
    axis.text.y        = element_text(colour = "grey40", size = 7,
                                      hjust = 1, margin = margin(r = 4)),
    axis.text.x        = element_blank(),
    axis.title.x       = element_text(colour = "grey50", size = 7.5,
                                      margin = margin(t = 6)),
    axis.ticks         = element_blank(),
    legend.position    = "top",
    legend.justification = "left",
    legend.title       = element_text(colour = "grey30", size = 7.5),
    legend.text        = element_text(colour = "grey40", size = 7),
    plot.title         = element_text(colour = "grey10", size = 13,
                                      face = "bold", margin = margin(b = 4)),
    plot.subtitle      = element_text(colour = "grey40", size = 8,
                                      margin = margin(b = 12)),
    plot.caption       = element_text(colour = "grey60", size = 7,
                                      hjust = 0, margin = margin(t = 8)),
    plot.margin        = margin(16, 16, 12, 16)
  ) +

  labs(
    title    = "Polling Place × SA1 Allocation — Wentworth",
    subtitle = "Bar height = share of polling place turnout · Colour = distance to SA1 centroid · Right margin = local vs distant vote fraction",
    caption  = "SA1 columns sorted by nearest polling place (geographic PC1), then distance within PP.\nLocal threshold: 2 km."
  )

# ── 7. Save ────────────────────────────────────────────────────────────────────
# Aspect ratio: wide enough to show 350 SA1 columns legibly
ggsave(
  "wentworth_sa1_matrix.pdf",
  plot   = p_plot,
  width  = 22,
  height = 10,
  units  = "in",
  device = cairo_pdf
)

# PNG for quick inspection
ggsave(
  "wentworth_sa1_matrix.png",
  plot   = p_plot,
  width  = 22,
  height = 10,
  units  = "in",
  dpi    = 150
)