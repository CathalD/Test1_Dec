# Blue carbon analysis and mapping

How much carbon is stored in the soils of a tidal marsh, and where?

This project goes from a field spreadsheet of 12 sediment cores to maps of soil carbon,
one step at a time. Each script asks one question, and you run it line by line,
like a data scientist working through a new dataset.

There are two folders, and each one is a complete project with its own scripts, data and outputs:

| Folder | What it is |
|---|---|
| [`test/`](test/) | **Start here.** Simulated cores from a marsh near Boundary Bay. Every picture below comes from this folder |
| [`chemainus/`](chemainus/) | The real analysis of 12 cores from the Chemainus Estuary |

The two folders run the same scripts. Only the data and a few settings (map cell size and mesh) differ.

---

## 1. Get the project

You need [R](https://cran.r-project.org/) and [RStudio](https://posit.co/download/rstudio-desktop/).
Then, in the RStudio console:

```r
install.packages(c("usethis", "renv"))

# Download a copy of the project from GitHub and open it
usethis::create_from_github("CathalD/Test1_Dec", fork = FALSE)
```

This makes a folder called `Test1_Dec`. Inside it, open `bluecarbon_analysis_and_mapping/test/test.Rproj`.
(For the real data, open `bluecarbon_analysis_and_mapping/chemainus/chemainus.Rproj` instead.)

## 2. Use the same packages we used

Different package versions can give different answers. `renv` keeps a list of every package
and its version (`renv.lock`), so everyone runs the analysis in the same environment.

```r
renv::restore()   # install the same package versions as us (the first time takes a while)
renv::status()    # check - it should say the project is in a consistent state
```

Each folder has its own `renv.lock`, so run these once in each project you open.

We used R 4.6.0. INLA does not come from CRAN, but `renv` knows where to get it.

## 3. Run it

1. In the project you opened, open `run_analysis.R` and run **Step 1**. These are the settings: the depth interval, the map cell size, the mesh and the priors.
2. Open each Part below, in order, and run it line by line.
3. To run everything for all four depth intervals (0-15, 15-30, 30-50 and 50-100 cm), run Steps 2 to 4 of `run_analysis.R`.

### The maps, ready for ArcGIS or QGIS

The carbon maps are saved in `outputs/maps`, one folder and one geopackage for each model:

| File | Model |
|---|---|
| `inlabru/inlabru_stock.gpkg` | inlabru (INLA), from our cores (Part 2C) |
| `sdmTMB/sdmTMB_stock.gpkg` | sdmTMB, from our cores (Part 2C) |
| `inlabru_with_prior/inlabru_with_prior_stock.gpkg` | inlabru, starting from the Janousek prior (Part 2D) |
| `sdmTMB_with_prior/sdmTMB_with_prior_stock.gpkg` | sdmTMB, starting from the Janousek prior (Part 2D) |

Each geopackage has one layer for each depth: `stock_0_15`, `stock_15_30`, `stock_30_50`, `stock_50_100`,
and the totals `stock_0_30`, `stock_0_50` and `stock_0_100` (from Step 4).
Every map cell has `stock_pred` (the mean) and `stock_lower` / `stock_upper` (the 95% range), all in kg C/m².
For the totals, the range is cautious: adding the limits makes it wider than 95%.
The maps are in WGS 84 / UTM zone 10N (EPSG:32610). In ArcGIS Pro, drag the `.gpkg` file into the map and pick the layer.

---

## What this analysis does

```mermaid
flowchart LR
  A["Part 1<br/>Field sheet to<br/>carbon stocks"] --> B["2A<br/>Spatial<br/>relationships"]
  B --> C["2B<br/>Covariates"]
  C --> D["2C<br/>Bayesian<br/>models"]
  D --> E["2D<br/>Prior data"]
  E --> F["2E<br/>Which model<br/>is best?"]
  Z["Part 0<br/>Janousek<br/>dataset"] --> E
```

Every map tries to answer the same question: **when we predict carbon at a new place,
how much should each core count?** Each Part gives a different answer, and we test every
answer the same way: hide one core, predict it from the others, and see how far off we are.

### Part 1 - From the field sheet to carbon stocks

Ingest and organize the Excel workbook, correct for compaction, and calculate the carbon stock
of each core in each depth interval.

<img src="test/outputs/part1_stocks/carbon_profiles.png" width="600">

<details>
<summary>The maths</summary>

Pushing a tube into soft mud squashes the core. Compaction is how much shorter the core came out:

$$
c = \frac{\text{inserted length} - \text{inner depth}}{\text{core length}}
$$

Each depth is stretched back, and the same mass is spread over more volume:

$$
z_{\text{corrected}} = \frac{z}{1 - c} \qquad \rho_{\text{corrected}} = \rho\,(1 - c)
$$

The carbon stock is the sum over the sections, with bulk density $\rho$ (g/cm³), carbon fraction $f$ and thickness $h$ (cm).
Multiplying by 10 turns g/cm² into kg/m²:

$$
S = 10 \sum_i \rho_i \, f_i \, h_i
$$

</details>

### Part 2A - What is the spatial relationship between the data and within the AOI?

Are cores close together more alike than cores far apart? We test it with a variogram, then
calculate covariance three ways: none (the average), IDW and kriging. Then we introduce the prediction grid.

<img src="test/outputs/part2a_spatial/model_comparison_0_15.png" width="700">

<details>
<summary>The maths</summary>

The variogram is half the squared difference between pairs of cores, grouped by the distance $h$ between them:

$$
\gamma(h) = \frac{1}{2N(h)} \sum_{\text{pairs at } h} \big(y_i - y_j\big)^2
$$

IDW weights each core by distance $d$, with a power $p$:

$$
\hat y = \frac{\sum_i w_i\, y_i}{\sum_i w_i}, \qquad w_i = \frac{1}{d_i^{\,p}}
$$

We score each method on hidden cores, on the log scale:

$$
\text{RMSE} = \sqrt{\frac{1}{n}\sum_i \big(\hat y_{-i} - y_i\big)^2}
$$

</details>

### Part 2B - How about other things we can measure? Covariates

Covariates are maps of things we can measure everywhere, like elevation, NDVI and radar (Sentinel-1 VH).
We look for linear relationships first, then non-linear ones (PCA of AlphaEarth and random forest).

<img src="test/outputs/part2b_covariates/covariate_maps_0_15.png" width="700">

Collect your own covariates with the Google Earth Engine scripts in [`test/gee/`](test/gee/):

- `BlueCarbon_Coastal_Export.js` - elevation, NDVI, Sentinel-1 VH and the AlphaEarth layers
- `BlueCarbon_AlphaEarth_Export.js` - the 64 AlphaEarth layers only

Change the asset IDs at the top of each script to your own AOI and cores.
In the test folder the elevation, NDVI and VH layers are **fake** (see `test/make_test_data.R`), so do not read anything into their relationships with carbon.

<details>
<summary>The maths</summary>

A straight line on the log scale:

$$
\log S = \beta_0 + \beta_1 x + \varepsilon, \qquad \varepsilon \sim N(0, \sigma^2)
$$

Back on the original scale, $e^{\hat y}$ is the median. The mean, which we can add up over area and depth, is:

$$
\text{mean} = e^{\hat y + \sigma^2/2}
$$

</details>

### Part 2C - Bayesian models: how can prior information help us make better predictions?

The prediction grid becomes a mesh, the spatial relationship becomes a Matérn kernel, and we give the model
prior information about it. Then we test the prior assumptions: does the answer change if we change the prior?

<img src="test/outputs/part2c_bayesian/range_prior_posterior_0_15.png" width="600">

<details>
<summary>The maths</summary>

The model, with a smooth spatial field $u(s)$:

$$
\log S(s) = \beta_0 + u(s) + \varepsilon
$$

The Matérn kernel says how alike two places are at distance $d$, with range $r$ (smoothness 1):

$$
\text{cor}(d) = \kappa d \, K_1(\kappa d), \qquad \kappa = \frac{\sqrt 8}{r}
$$

The PC priors are two plain statements:

$$
P(r < 300\text{ m}) = 0.05 \qquad P(\sigma_u > 2) = 0.05
$$

Bayes' rule updates the prior with our cores:

$$
p(\theta \mid y) \propto p(y \mid \theta)\, p(\theta)
$$

</details>

### Part 2D - Can prior data help us make better predictions?

We bring in the Janousek dataset (Part 0), hundreds of tidal marsh cores from the Pacific coast.
Should each core count equally? Or should cores whose marsh looks like ours in AlphaEarth count more?
Then we combine embedding space with geographic space.

<img src="test/outputs/part2d_prior_data/maps_0_15.png" width="700">

<details>
<summary>The maths</summary>

Two places are similar when their 64 AlphaEarth numbers point the same way (each list scaled to length 1):

$$
\text{sim}(a, b) = \mathbf a \cdot \mathbf b
$$

The covariance between two reference cores, in embedding space:

$$
k(a, b) = \sigma_e^2 \exp\!\left(-\frac{1 - \text{sim}(a, b)}{\ell}\right)
$$

The prior at a new place is a weighted average of the reference cores:

$$
\mu_{\text{prior}} = \bar y + \mathbf k^\top K^{-1} (\mathbf y - \bar y)
$$

Then our cores update it, with a level shift $\beta_0$ and a Matérn field $u(s)$ in geographic space:

$$
\log S(s) = \mu_{\text{prior}}(s) + \beta_0 + u(s) + \varepsilon
$$

</details>

### Part 2E - Given our analysis, which model is best?

AIC and WAIC score how well each model fits, with a penalty for every extra piece.
The last check is still the fair one: predicting hidden cores.

<img src="test/outputs/part2e_best_model/model_comparison_0_15.png" width="600">

<details>
<summary>The maths</summary>

$$
\text{AIC} = -2 \log L + 2k \qquad \text{AICc} = \text{AIC} + \frac{2k(k+1)}{n - k - 1}
$$

WAIC is the Bayesian version. It uses the whole posterior instead of the single best fit:

$$
\text{WAIC} = -2 \sum_i \log \bar p(y_i) + 2 \sum_i \text{Var}\big[\log p(y_i \mid \theta)\big]
$$

Lower is better, and a gap under 2 is a tie.

</details>

---

## Inside each project folder

| Folder | What is in it |
|---|---|
| `data/field` | The field workbook |
| `data/boundary` | The study area (AOI) |
| `data/covariates` | Covariate rasters and the values at our cores |
| `data/reference` | The Janousek et al. (2025) tables |
| `gee` | Google Earth Engine scripts to collect covariates |
| `outputs` | One folder for each Part, plus `maps` with the four map geopackages |

`chemainus/docs/math_lesson.html` is a longer lesson on the maths behind every Part.
`test/make_test_data.R` shows how the test data was made.

## References

- Janousek et al. (2025), [Blue carbon stocks along the Pacific coast of North America](https://www.usgs.gov/publications/blue-carbon-stocks-along-pacific-coast-north-america-are-mainly-driven-local-rather), Global Biogeochemical Cycles 39.
- Brown et al. (2025), [AlphaEarth Foundations](https://arxiv.org/abs/2507.22291), arXiv 2507.22291.
- Lindgren, Rue & Lindström (2011), [the SPDE approach](https://lup.lub.lu.se/search/publication/2065439), JRSS B 73(4).
- Simpson et al. (2017), [penalised complexity priors](https://www.projecteuclid.org/euclid.ss/1491465621), Statistical Science 32(1).
- Anderson et al. (2025), [sdmTMB](https://www.jstatsoft.org/article/view/v115i02), Journal of Statistical Software 115(2).
