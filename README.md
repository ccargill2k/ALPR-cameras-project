# ALPR-cameras-project
A project completed on ALPR cameras, specifically flock, and any relationship their placement and/or count may have with certain factors, such as population density, median household income, and race/ethnicity with the help of AI.
Four datasets were gathered together to create a merged final dataset for testing any relationships between ALPR camera placement/count and the population density, median household income, and race/ethnicity statewide, with county fixed effects, and by individual tract within counties. 
The following references are derived from the Research Report (ALPR_Final_Report.docx):

- ALPR camera information: Flock Locations. (2026). Flock Safety ALPR Camera Locations — United States [Data set]. https://flocklocations.com
- Median Household Income: U.S. Census Bureau. (2024). Median Household Income in the Past 12 Months (in 2024 Inflation-Adjusted Dollars). American Community Survey, ACS 5-Year Estimates Detailed Tables, Table B19013. Retrieved November 29, 2026, from https://data.census.gov/table/ACSDT5Y2024.B19013?q=B19013&g=040XX00US12$1400000&y=2024.
- Race/Ethnicity: U.S. Census Bureau. (2024). Hispanic or Latino Origin by Race. American Community Survey, ACS 5-Year Estimates Detailed Tables, Table B03002. Retrieved November 29, 2026, from https://data.census.gov/table/ACSDT5Y2024.B03002?q=B03002&g=040XX00US12$1400000&y=2024.
- Line Shapefile: U.S. Department of Commerce, U.S. Census Bureau, Geography Division. (2026). U.S. Census Bureau, Department of Commerce - Tiger/Line Shapefile, 2024, State, Florida, FL, census tract. Data.gov. https://catalog.data.gov/dataset/tiger-line-shapefile-2024-state-florida-fl-census-tract

The final merged dataset (florida_tract_analysis_data.csv) combines these four datasets by joining shared variables, GEOID and latitude/longitude.
The merged dataset was used for testing, such as with the models Logistic Regression, Negative Binomial, Within-Between, and so on. The Research Report includes the motivation, literature survey, methods, results, discussion, limitations, conclusion, and an appendix with all figures, references, and code in one single document.
