# Panel QA: Ogallala and Edwards-Trinity (High Plains), GMA 2, winters 2000-2026

| Step | Rows | Wells |
|---|---:|---:|
| Aquifer is Ogallala, Edwards-Trinity (High Plains), Ogallala/Edwards-Trinity (High Plains) | 371,254 | 13,765 |
| In GMA 2 (well file) | 217,384 | 7,977 |
| Publishable, with a water elevation and a date | 205,310 | 7,674 |
| Winter (months [12, 1, 2, 3]), 2000 to 2026 | 62,259 | 2,912 |
| Exact duplicates removed | 62,258 | 2,912 |
| One value per well and winter | 48,582 | 2,912 |
| Within-winter range <= 15 ft | 48,566 | 2,912 |
| Coordinates present and |LSE - 3DEP| <= 50 ft | 48,509 | 2,905 |
| Temporal spikes removed (|resid| > 10.0 ft) | 48,184 | 2,904 |
| Wells with >= 3 winters | 47,899 | 2,669 |

- Exact duplicates removed: 1
- Elevation identity (LSE - depth to water = water elevation) off by > 1 ft: 0 of 62,258 readings
- Well-winters dropped for within-winter range: 16
- Wells dropped by the location check or missing coordinates: 7
- Temporal spikes: robust SD of residuals 0.99 ft, threshold 10 ft
- Wells by number of winters: >= 10: 2,034; >= 15: 1,736; >= 20: 1,379; all: 2,669

## Wells measured each winter

| Winter | Wells |
|---|---:|
| 2000 | 1,724 |
| 2001 | 1,709 |
| 2002 | 1,866 |
| 2003 | 1,799 |
| 2004 | 1,768 |
| 2005 | 1,894 |
| 2006 | 1,751 |
| 2007 | 1,755 |
| 2008 | 1,741 |
| 2009 | 1,573 |
| 2010 | 1,612 |
| 2011 | 1,820 |
| 2012 | 1,681 |
| 2013 | 1,837 |
| 2014 | 1,896 |
| 2015 | 1,881 |
| 2016 | 1,773 |
| 2017 | 1,812 |
| 2018 | 1,787 |
| 2019 | 1,836 |
| 2020 | 1,851 |
| 2021 | 1,819 |
| 2022 | 1,795 |
| 2023 | 1,744 |
| 2024 | 1,771 |
| 2025 | 1,786 |
| 2026 | 1,618 |

## Wells by county

| County | Wells |
|---|---:|
| Dawson | 224 |
| Gaines | 190 |
| Lubbock | 182 |
| Terry | 175 |
| Lamb | 165 |
| Hale | 162 |
| Deaf Smith | 152 |
| Bailey | 146 |
| Parmer | 138 |
| Castro | 138 |
| Floyd | 135 |
| Hockley | 126 |
| Cochran | 118 |
| Lynn | 115 |
| Crosby | 108 |
| Swisher | 103 |
| Yoakum | 92 |
| Martin | 80 |
| Andrews | 45 |
| Howard | 33 |
| Briscoe | 29 |
| Garza | 8 |
| Borden | 4 |
| Potter | 1 |

## Mean change from the previous winter (wells measured in both, unweighted)

| Winter | Wells | Mean (ft) | Median (ft) |
|---|---:|---:|---:|
| 2001 | 1,578 | -1.11 | -0.93 |
| 2002 | 1,662 | -1.08 | -0.75 |
| 2003 | 1,698 | -1.10 | -0.86 |
| 2004 | 1,613 | -1.59 | -1.13 |
| 2005 | 1,677 | +0.97 | +0.43 |
| 2006 | 1,667 | -0.67 | -0.48 |
| 2007 | 1,629 | -0.91 | -0.83 |
| 2008 | 1,598 | +0.27 | +0.20 |
| 2009 | 1,392 | -1.18 | -0.75 |
| 2010 | 1,468 | -1.42 | -1.10 |
| 2011 | 1,513 | -0.14 | -0.18 |
| 2012 | 1,541 | -2.16 | -1.64 |
| 2013 | 1,543 | -1.59 | -1.20 |
| 2014 | 1,731 | -1.05 | -0.86 |
| 2015 | 1,769 | -0.54 | -0.46 |
| 2016 | 1,728 | +0.50 | +0.13 |
| 2017 | 1,671 | -0.22 | -0.24 |
| 2018 | 1,651 | -0.39 | -0.25 |
| 2019 | 1,692 | -0.88 | -0.68 |
| 2020 | 1,771 | -0.58 | -0.42 |
| 2021 | 1,750 | -1.38 | -1.00 |
| 2022 | 1,698 | -0.54 | -0.35 |
| 2023 | 1,662 | -0.65 | -0.47 |
| 2024 | 1,632 | -0.85 | -0.65 |
| 2025 | 1,689 | -0.69 | -0.49 |
| 2026 | 1,556 | -0.50 | -0.36 |
