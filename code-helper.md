## 1Your data

One row per respondent, one column per variable, all categorical.

Use the example file that comes with edubn (synthetic, 92 rows)

Use my own CSV file

Read the column names from your file (optional)

The file is read on this page only. Nothing is uploaded or stored.

Or paste the column names

Where do I get the column names?

- From a spreadsheet: select the header row, copy, and paste here.
- From R: run `dput(names(read.csv("your_file.csv")))` and paste what it
  prints.
- Or type them, separated by commas, semicolons or new lines. A name
  that contains a space needs commas or quotes around it.

Where the file is, as R should read it

Let me pick the file in a window when I run the code

Fill in the tutorial example

## 2Variables and tiers

A tier is a group of variables that come before the next one. An arrow
may never point from a later tier back to an earlier one. Typical order:
background, schooling, technology use, outcomes.

Number of tiers 2 3 4 5 6

 

Set the order of the levels

Write each variable's levels from lowest to highest, separated by
commas. The last level is the one reported as the “top” level.

## 3What to run

The network is always learned. Tick what you want after it.

Seed (write it in your report)

Bootstrap resamples

Cores

Searchtabu hill climbing

ScoreBDe BIC

Show a summary table and a plot of the network

------------------------------------------------------------------------

How many respondents do I need? (`bn_sample_size`)

Respondents (n)

Variables (p)

Effect sizeweak moderate strong

Leave n and p empty to take them from your file.

Does the network depend on my settings? (`bn_sensitivity`)

Answer one of the six equity questions (`bn_ask`)

Question Decoupling: are x and z independent? Screening off: does z
screen off x? Channel: does x act directly or through others?
Compensability: can z make up for x? Leverage: which single change moves
an outcome most? Access versus engagement: is the use variable x linked
to the others?

x

z

Test one conditional independence (`bn_ci_test`)

x

y

Given (optional)

Effect of an intervention, with an interval (`bn_effect`)

Exposure

Intervalfixed structure (fast) whole pipeline (slower) model averaged
(slowest, needs BiDAG) none

Lower level (optional)

Higher level (optional)

Run the verification checklist (`bn_check`)

What can my network recover at this n? (`bn_power`, slow)

Draw a synthetic file and check what it discloses (`bn_synthetic`)

Write a Word report (`bn_report`)

File name

Outcome variables (used by the question, the effect and the report)

## Your R code

Copy code

Download .R file

``` code
```

This page runs in your browser. It does not send your file or your
choices anywhere.
