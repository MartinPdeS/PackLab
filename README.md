# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PackLab/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|------------------------------------ | -------: | -------: | -------: | -------: | ---------: | --------: |
| PackLab/mixture.py                  |       43 |        6 |       16 |        6 |     79.66% |32, 38, 40, 42, 55, 58 |
| PackLab/monte\_carlo/diagnostics.py |      101 |        6 |       40 |        7 |     90.78% |55-\>59, 120, 122, 130, 166, 198, 212 |
| PackLab/monte\_carlo/ensemble.py    |       97 |        8 |       24 |        9 |     85.95% |59, 66, 93, 102, 107, 139, 165, 170-\>166, 177 |
| PackLab/monte\_carlo/geometry.py    |      123 |        5 |       36 |        5 |     93.71% |24, 35, 55, 136, 209 |
| PackLab/monte\_carlo/persistence.py |      135 |       24 |       58 |       16 |     79.27% |73, 87-90, 94, 106, 116, 135, 139, 141, 143, 150, 151-\>154, 192, 196, 221-222, 257, 269, 273-274, 276, 281, 283, 285, 287 |
| PackLab/monte\_carlo/reciprocal.py  |       86 |        7 |       32 |        5 |     89.83% |33, 38, 84, 90, 93, 120, 132 |
| PackLab/monte\_carlo/results.py     |      200 |        7 |       48 |        9 |     93.55% |97-\>99, 189-191, 354, 357-\>360, 456-\>458, 461, 465, 475, 509-\>528, 553 |
| PackLab/monte\_carlo/structure.py   |      104 |        8 |       36 |        9 |     87.86% |150, 152, 208, 214, 217, 219, 235, 240, 258-\>267 |
| PackLab/scattering/data.py          |      216 |       14 |       62 |       14 |     89.93% |176, 303, 307, 332, 336, 345, 370, 372, 380, 624, 626, 628, 633, 635 |
| PackLab/scattering/model.py         |       59 |       17 |       26 |        6 |     72.94% |68, 73, 81, 83, 85, 107-119 |
| PackLab/scattering/plottings.py     |       51 |        0 |       24 |        2 |     97.33% |89-\>92, 165-\>168 |
| PackLab/scattering/transport.py     |       55 |       38 |       16 |        0 |     23.94% |52-57, 73-101, 116-124, 133-149 |
| **TOTAL**                           | **1288** |  **140** |  **420** |   **88** | **85.71%** |           |

2 files skipped due to complete coverage.


## Setup coverage badge

Below are examples of the badges you can use in your main branch `README` file.

### Direct image

[![Coverage badge](https://raw.githubusercontent.com/MartinPdeS/PackLab/python-coverage-comment-action-data/badge.svg)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PackLab/blob/python-coverage-comment-action-data/htmlcov/index.html)

This is the one to use if your repository is private or if you don't want to customize anything.

### [Shields.io](https://shields.io) Json Endpoint

[![Coverage badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/MartinPdeS/PackLab/python-coverage-comment-action-data/endpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PackLab/blob/python-coverage-comment-action-data/htmlcov/index.html)

Using this one will allow you to [customize](https://shields.io/endpoint) the look of your badge.
It won't work with private repositories. It won't be refreshed more than once per five minutes.

### [Shields.io](https://shields.io) Dynamic Badge

[![Coverage badge](https://img.shields.io/badge/dynamic/json?color=brightgreen&label=coverage&query=%24.message&url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FPackLab%2Fpython-coverage-comment-action-data%2Fendpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PackLab/blob/python-coverage-comment-action-data/htmlcov/index.html)

This one will always be the same color. It won't work for private repos. I'm not even sure why we included it.

## What is that?

This branch is part of the
[python-coverage-comment-action](https://github.com/marketplace/actions/python-coverage-comment)
GitHub Action. All the files in this branch are automatically generated and may be
overwritten at any moment.