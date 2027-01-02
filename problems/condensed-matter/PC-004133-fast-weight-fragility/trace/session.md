# Selected research tool record for PC-4133

2027-01-02 UTC. Credentials, local infrastructure and unrelated output omitted.

- 11:08:19–11:14:32. Read the Commons statement and searched issues by ID and integrated spectral terminology. No earlier matching solution located.
- 11:17:39–11:20:14. Checked the [review](https://www.mdpi.com/1099-4300/24/8/1101) and the 2005 analysis. The definitions distinguish panel (a)'s spectral-height statistic from panel (b)'s area ratio. Direct inline figure viewing did not supply numeric coordinates.
- 11:21:05 onward. Retrieved the public article for scientific analysis. Located the caption on p. 27. Extracted two panels and identified panel (b) by its axes. Checked the six marker positions visually against the plot.
- 11:23:55. First pass used marker centroids at pixel precision. It gave a scale near 490 and an absolute prediction error near 7. The last digits were too fine for graph readings.
- 11:31:01. Reran after rounding each ratio and fragility before fitting. Sample checks are below.

```text
R = 0.05, 0.08, 0.10, 0.13, 0.14, 0.20
m = 22, 44, 50, 60, 81, 90
10000 sum R^2 = 954
100 sum R m = 4676
delete-one mean absolute error about 7
largest absolute delete-one discrepancy about 16
three independent spectral area checks passed
```

- 11:33:11–11:33:50. Further literature search on soft modes and cooperative activation, and final card and title search. The proportionality itself is prior experimental work. No competing PC-4133 submission found.
