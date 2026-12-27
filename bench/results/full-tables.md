
#### AR(1) chain

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 298 |   3% | **0.044** | **0.044** | 0.051 | 174 | 0.3 | 0.22 | 0.65 | 0.059 | 0.081 |
| 1,000 | 2,998 | 0.3% | **0.18** | **0.18** | 0.31 | 178 | 0.42 | 0.44 | 0.87 | 4.8 | 5.5 |
| 10,000 | 30K | 0.03% | **1.5** | **1.5** | 3 | 197 | **1.5** | 2.7 | 2.9 | 543 | 3,644 |
| 100,000 | 300K | 0.003% | 15 | 15 | 30 | 434 | **13** | 26 | 23 | too big | too big |
| 1,000,000 | 3.0M | 0.0003% | **156** | **154** | 339 | 3,464 | **159** | 312 | 255 | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 30K | 0.03% | **1.6** | **1.5** | 3 | 195 | 1.7 | 552 | 3,617 |
| 100,000 | 300K | 0.003% | 15 | 15 | 30 | 430 | **14** | too big | too big |
| 1,000,000 | 3.0M | 0.0003% | **155** | **153** | 343 | 3,499 | 179 | too big | too big |

#### AR(1) chain diagonal

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 100 | 298 |   3% | **0.03** | 0.034 | 0.22 |
| 1,000 | 2,998 | 0.3% | **0.15** | 0.22 | 0.37 |
| 10,000 | 30K | 0.03% | **1.4** | 2.1 | 1.9 |
| 100,000 | 300K | 0.003% | **14** | 22 | 17 |
| 1,000,000 | 3.0M | 0.0003% | **143** | 255 | 185 |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 30K | 0.03% | **1.4** | 2.1 | 5.7 |
| 100,000 | 300K | 0.003% | **14** | 22 | 55 |
| 1,000,000 | 3.0M | 0.0003% | **143** | 254 | 583 |

#### nested effects

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 103 | 691 | 6.5% | **0.052** | **0.052** | 0.055 | 173 | 0.31 | 0.26 | 0.69 | 0.06 | 0.087 |
| 1,002 | 6,822 | 0.68% | **0.23** | **0.24** | 0.32 | 179 | 0.49 | 1.4 | 1.1 | 4.5 | 5.5 |
| 10,003 | 68K | 0.068% | **2.1** | **2.1** | 3 | 197 | 2.2 | 75 | 5.2 | 513 | 3,574 |
| 100,002 | 682K | 0.0068% | 21 | 21 | 31 | 404 | **20** | 6,988 | 47 | too big | too big |
| 1,000,003 | 6.8M | 0.00068% | **216** | **217** | 361 | 5,768 | **213** | > 60 s | 460 | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,003 | 68K | 0.068% | **2.1** | **2.1** | 3 | 197 | 2.7 | 513 | 3,458 |
| 100,002 | 682K | 0.0068% | **21** | **21** | 31 | 405 | 25 | too big | too big |
| 1,000,003 | 6.8M | 0.00068% | **218** | **217** | 361 | 5,048 | 266 | too big | too big |

#### nested effects diagonal

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 103 | 691 | 6.5% | **0.037** | **0.038** | 0.23 |
| 1,002 | 6,822 | 0.68% | **0.2** | 0.23 | 0.71 |
| 10,003 | 68K | 0.068% | **1.9** | 2.3 | 26 |
| 100,002 | 682K | 0.0068% | **19** | 23 | 2,367 |
| 1,000,003 | 6.8M | 0.00068% | **197** | 247 | > 60 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,003 | 68K | 0.068% | **1.9** | 2.3 | 19 |
| 100,002 | 682K | 0.0068% | **19** | 23 | 1,336 |
| 1,000,003 | 6.8M | 0.00068% | **198** | 245 | > 60 s |

#### 2D grid

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 460 | 4.6% | **0.062** | **0.06** | 0.077 | 177 | 0.33 | 0.25 | 0.73 | 0.071 | 0.08 |
| 1,024 | 4,992 | 0.48% | 0.5 | **0.46** | 0.76 | 180 | 1 | 0.9 | 2.6 | 6.8 | 7.6 |
| 10,000 | 50K | 0.05% | **6.4** | **6.2** | 11 | 233 | 26 | 9.9 | 52 | 821 | 3,868 |
| 99,856 | 498K | 0.005% | **80** | 101 | 175 | 992 | 696 | 187 | 2,108 | too big | too big |
| 1,000,000 | 5.0M | 0.0005% | **1,108** | 2,049 | 2,422 | 13 s | 18 s | 4,595 | 54 s | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 50K | 0.05% | **6.3** | **6.2** | 11 | 232 | 22 | 821 | 3,615 |
| 99,856 | 498K | 0.005% | **49** | 56 | 177 | 993 | 575 | too big | too big |
| 1,000,000 | 5.0M | 0.0005% | **730** | 861 | 2,442 | 13 s | 14 s | too big | too big |

#### 2D grid diagonal

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 100 | 460 | 4.6% | **0.044** | 0.054 | 0.24 |
| 1,024 | 4,992 | 0.48% | **0.43** | 0.53 | 1.2 |
| 10,000 | 50K | 0.05% | **5.3** | 7.3 | 36 |
| 99,856 | 498K | 0.005% | **64** | 92 | 1,311 |
| 1,000,000 | 5.0M | 0.0005% | **841** | 1,221 | 38 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 50K | 0.05% | **5.3** | 7.6 | 21 |
| 99,856 | 498K | 0.005% | **32** | 94 | 634 |
| 1,000,000 | 5.0M | 0.0005% | **464** | 1,239 | 18 s |

#### 2D SPDE

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1,104 |  11% | 0.09 | **0.081** | 0.1 | 177 | 0.38 | 0.31 | 0.85 | 0.095 | **0.082** |
| 1,024 | 13K | 1.2% | **1.1** | **1.1** | 1.5 | 183 | 3.8 | 2 | 9 | 12 | 7.6 |
| 10,000 | 128K | 0.13% | **14** | 17 | 21 | 299 | 88 | 31 | 264 | 1,564 | 3,851 |
| 99,856 | 1.3M | 0.013% | **192** | 349 | 349 | 2,330 | 2,996 | 814 | 8,995 | too big | too big |
| 1,000,000 | 13M | 0.0013% | **3,527** | 8,806 | 16 s | 47 s | > 60 s | 25 s | > 60 s | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 128K | 0.13% | **9** | 10 | 22 | 298 | 77 | 1,564 | 3,620 |
| 99,856 | 1.3M | 0.013% | **115** | 136 | 354 | 2,328 | 2,543 | too big | too big |
| 1,000,000 | 13M | 0.0013% | **2,546** | 3,110 | 14 s | 46 s | > 60 s | too big | too big |

#### 2D SPDE diagonal

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 100 | 1,104 |  11% | **0.071** | **0.069** | 0.29 |
| 1,024 | 13K | 1.2% | **0.95** | 1 | 5.6 |
| 10,000 | 128K | 0.13% | **11** | 14 | 190 |
| 99,856 | 1.3M | 0.013% | **146** | 193 | 7,809 |
| 1,000,000 | 13M | 0.0013% | **2,481** | 6,863 | > 60 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 128K | 0.13% | **6** | 15 | 84 |
| 99,856 | 1.3M | 0.013% | **68** | 199 | 3,166 |
| 1,000,000 | 13M | 0.0013% | **1,413** | 6,928 | > 60 s |

#### 3D grid

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 125 | 725 | 4.6% | 0.089 | **0.084** | 0.12 | 177 | 0.38 | 0.3 | 0.84 | 0.12 | 0.11 |
| 1,000 | 6,400 | 0.64% | **1** | 1.1 | 1.5 | 183 | 4.5 | 2.4 | 9.9 | 11 | 5.6 |
| 10,648 | 72K | 0.063% | **27** | 63 | 47 | 449 | 528 | 182 | 2,009 | 3,198 | 4,343 |
| 97,336 | 669K | 0.0071% | **1,549** | 6,922 | 1,657 | 15 s | 35 s | 26 s | > 60 s | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,648 | 72K | 0.063% | **20** | 25 | 49 | 443 | 513 | 3,203 | 4,292 |
| 97,336 | 669K | 0.0071% | **1,290** | 2,077 | 1,659 | 15 s | 31 s | too big | too big |

#### 3D grid diagonal

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 125 | 725 | 4.6% | **0.069** | 0.082 | 0.3 |
| 1,000 | 6,400 | 0.64% | **0.84** | 1.1 | 6.9 |
| 10,648 | 72K | 0.063% | **21** | 29 | 1,247 |
| 97,336 | 669K | 0.0071% | 1,252 | **1,137** | > 60 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,648 | 72K | 0.063% | **13** | 31 | 470 |
| 97,336 | 669K | 0.0071% | **985** | 1,139 | 41 s |

#### density

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.31** | **0.32** | 0.52 | 187 | 0.56 | 0.61 | 1.2 | 6.1 | 33 |
| 2,000 | 8,000 | 0.2% | **1.8** | 2.4 | 3 | 202 | 13 | 7 | 24 | 36 | 33 |
| 2,000 | 20K | 0.5% | **12** | 30 | 24 | 364 | 312 | 269 | 739 | 243 | 31 |
| 2,000 | 80K |   2% | 39 | 127 | 92 | 888 | 1,385 | 983 | 3,707 | 762 | **31** |
| 2,000 | 400K |  10% | 46 | 183 | 121 | 1,217 | 2,253 | 741 | 5,927 | 1,091 | **32** |
| 2,000 | 2.0M |  50% | 52 | 191 | 63 | 1,660 | 2,285 | 741 | 6,685 | 1,170 | **32** |
| 2,000 | 4.0M | 100% | 72 | 208 | 51 | 1,391 | 2,292 | 683 | 6,665 | 1,175 | **32** |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.32** | **0.31** | 0.51 | 189 | 1 | 6.2 | 34 |
| 2,000 | 8,000 | 0.2% | **1.9** | 2.4 | 3.3 | 203 | 13 | 36 | 34 |
| 2,000 | 20K | 0.5% | **10** | 13 | 26 | 364 | 313 | 243 | 33 |
| 2,000 | 80K |   2% | **30** | 40 | 92 | 890 | 1,386 | 761 | 33 |
| 2,000 | 400K |  10% | 41 | 58 | 123 | 1,220 | 2,254 | 1,091 | **34** |
| 2,000 | 2.0M |  50% | 48 | 67 | 65 | 1,661 | 2,285 | 1,171 | **34** |
| 2,000 | 4.0M | 100% | 66 | 86 | 53 | 1,382 | 2,293 | 1,177 | **34** |

#### density diagonal

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.28** | 0.41 | wrong |
| 2,000 | 8,000 | 0.2% | **1.5** | 2 | wrong |
| 2,000 | 20K | 0.5% | **9.7** | 17 | 371 |
| 2,000 | 80K |   2% | **33** | 48 | 2,006 |
| 2,000 | 400K |  10% | **37** | 73 | 3,374 |
| 2,000 | 2.0M |  50% | 44 | **39** | 3,662 |
| 2,000 | 4.0M | 100% | 63 | **48** | 3,681 |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.28** | 0.4 | wrong |
| 2,000 | 8,000 | 0.2% | **1.5** | 2.3 | wrong |
| 2,000 | 20K | 0.5% | **7.8** | 18 | 155 |
| 2,000 | 80K |   2% | **24** | 48 | 784 |
| 2,000 | 400K |  10% | **33** | 75 | 1,398 |
| 2,000 | 2.0M |  50% | **41** | **42** | 1,536 |
| 2,000 | 4.0M | 100% | 58 | **50** | 1,653 |

#### scenarios

One core:

| Scenario | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | 15 | 15 | 30 | 425 | **13** | 25 | 23 | too big | too big |
| Smooth trend (RW2) | 100K | 500K | 0.005% | 18 | 18 | 32 | 485 | **17** | 37 | 35 | too big | too big |
| Penalized splines | 50K | 1.0M | 0.042% | 35 | **26** | 32 | 545 | 29 | 70 | 70 | too big | too big |
| Nested random effects | 100K | 682K | 0.0068% | 21 | 21 | 31 | 396 | **19** | 6,984 | 47 | too big | too big |
| Crossed random effects | 20K | 399K | 0.1% | **72** | 90 | 87 | 897 | 314 | 987 | 836 | 6,123 | 28 s |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **97** | **98** | 137 | 752 | 168 | 36 s | 433 | too big | too big |
| Animal model (pedigree) | 10K | 67K | 0.067% | **65** | 225 | 140 | 1,044 | 1,640 | 1,340 | 6,759 | 4,947 | 3,857 |
| Spatial grid | 100K | 498K | 0.005% | **79** | 102 | 177 | 991 | 692 | 184 | 2,266 | too big | too big |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **115** | 184 | 217 | 1,189 | 1,347 | 469 | 4,269 | too big | too big |
| Space-time | 12K | 442K | 0.28% | **167** | 598 | 229 | 1,452 | 2,458 | 2,044 | 20 s | 11 s | 7,134 |
| 3D field | 27K | 184K | 0.025% | **130** | 428 | 263 | 1,459 | 2,628 | 1,361 | 13 s | too big | too big |
| Social network | 15K | 60K | 0.027% | **76** | 259 | 182 | 2,426 | 2,985 | 2,260 | 7,629 | 7,652 | 12 s |
| US counties (real) | 3,111 | 21K | 0.22% | 2.6 | **2.5** | 3.2 | 200 | 3.9 | 4.1 | 9.1 | 71 | 118 |
| World 1-degree cells (real) | 15K | 127K | 0.055% | 12 | **11** | 17 | 268 | 25 | 24 | 63 | 1,575 | 12 s |

Several cores:

| Scenario | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | 15 | 15 | 29 | 431 | **14** | too big | too big |
| Smooth trend (RW2) | 100K | 500K | 0.005% | **18** | **18** | 32 | 484 | **18** | too big | too big |
| Penalized splines | 50K | 1.0M | 0.042% | 35 | **26** | 31 | 543 | 30 | too big | too big |
| Nested random effects | 100K | 682K | 0.0068% | **21** | **21** | 31 | 394 | 25 | too big | too big |
| Crossed random effects | 20K | 399K | 0.1% | **71** | **74** | 87 | 891 | 320 | 7,002 | 28 s |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **78** | **78** | 138 | 748 | 207 | too big | too big |
| Animal model (pedigree) | 10K | 67K | 0.067% | **51** | 71 | 144 | 1,042 | 1,762 | 4,945 | 3,647 |
| Spatial grid | 100K | 498K | 0.005% | **49** | 56 | 177 | 989 | 575 | too big | too big |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **78** | 90 | 224 | 1,186 | 1,177 | too big | too big |
| Space-time | 12K | 442K | 0.28% | **125** | 181 | 229 | 1,455 | 2,407 | 11 s | 6,653 |
| 3D field | 27K | 184K | 0.025% | **95** | 132 | 269 | 1,459 | 2,465 | too big | too big |
| Social network | 15K | 60K | 0.027% | **56** | 79 | 184 | 2,419 | 3,240 | 7,660 | 11 s |
| US counties (real) | 3,111 | 21K | 0.22% | 2.6 | **2.4** | 3.2 | 197 | 3.7 | 69 | 119 |
| World 1-degree cells (real) | 15K | 127K | 0.055% | 12 | **12** | 17 | 268 | 23 | 1,572 | 12 s |

#### scenarios diagonal

One core:

| Scenario | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | **14** | 22 | 17 |
| Smooth trend (RW2) | 100K | 500K | 0.005% | **17** | 24 | 21 |
| Penalized splines | 50K | 1.0M | 0.042% | 33 | **24** | 30 |
| Nested random effects | 100K | 682K | 0.0068% | **19** | 23 | 2,370 |
| Crossed random effects | 20K | 399K | 0.1% | **68** | 78 | 551 |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **91** | 133 | 12 s |
| Animal model (pedigree) | 10K | 67K | 0.067% | **51** | 82 | 3,428 |
| Spatial grid | 100K | 498K | 0.005% | **63** | 91 | 1,310 |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **88** | 104 | 4,487 |
| Space-time | 12K | 442K | 0.28% | **129** | 144 | 6,681 |
| 3D field | 27K | 184K | 0.025% | **99** | 171 | 6,263 |
| Social network | 15K | 60K | 0.027% | **63** | 113 | wrong |
| US counties (real) | 3,111 | 21K | 0.22% | **2.3** | **2.4** | wrong |
| World 1-degree cells (real) | 15K | 127K | 0.055% | **11** | 12 | 38 |

Several cores:

| Scenario | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | **14** | 21 | 57 |
| Smooth trend (RW2) | 100K | 500K | 0.005% | **16** | 24 | 71 |
| Penalized splines | 50K | 1.0M | 0.042% | 33 | **24** | 53 |
| Nested random effects | 100K | 682K | 0.0068% | **19** | 23 | 1,321 |
| Crossed random effects | 20K | 399K | 0.1% | **69** | 78 | 244 |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **70** | 136 | 6,641 |
| Animal model (pedigree) | 10K | 67K | 0.067% | **38** | 86 | 1,328 |
| Spatial grid | 100K | 498K | 0.005% | **32** | 94 | 626 |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **51** | 110 | 1,582 |
| Space-time | 12K | 442K | 0.28% | **88** | 147 | 2,526 |
| 3D field | 27K | 184K | 0.025% | **64** | 177 | 2,440 |
| Social network | 15K | 60K | 0.027% | **44** | 115 | wrong |
| US counties (real) | 3,111 | 21K | 0.22% | **2.3** | **2.4** | wrong |
| World 1-degree cells (real) | 15K | 127K | 0.055% | **11** | 12 | 29 |

#### large

One core:

| Matrix | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **566** | 1,162 | 1,443 | 5,120 | 6,296 | 3,224 | 31 s | too big | too big |
| Crossed effects | 100K | 2.0M | 0.02% | **1,003** | 3,172 | 2,463 | 30 s | 32 s | > 60 s | > 60 s | too big | too big |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **193** | 205 | 377 | 3,693 | 205 | > 60 s | 376 | too big | too big |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **2,378** | 4,543 | 5,355 | 17 s | 18 s | > 60 s | > 60 s | too big | too big |
| Random graph, 3 per row | 100K | 300K | 0.003% | **720** | 3,259 | 1,275 | 37 s | 37 s | 33 s | > 60 s | too big | too big |
| Random graph, 4 per row | 100K | 400K | 0.004% | **12 s** | 65 s | 18 s | > 60 s | > 60 s | > 60 s | > 60 s | too big | too big |

Several cores:

| Matrix | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **408** | 505 | 1,468 | 5,125 | 5,426 | too big | too big |
| Crossed effects | 100K | 2.0M | 0.02% | **890** | 1,172 | 2,388 | 30 s | 35 s | too big | too big |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **191** | 206 | 375 | 3,780 | 215 | too big | too big |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **1,502** | 1,739 | 5,380 | 17 s | 16 s | too big | too big |
| Random graph, 3 per row | 100K | 300K | 0.003% | **598** | 959 | 1,226 | 38 s | 43 s | too big | too big |
| Random graph, 4 per row | 100K | 400K | 0.004% | **14 s** | 23 s | 16 s | > 60 s | > 60 s | too big | too big |

#### large diagonal

One core:

| Matrix | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **404** | 1,061 | 19 s |
| Crossed effects | 100K | 2.0M | 0.02% | **910** | 2,077 | 56 s |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **175** | 276 | > 60 s |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **1,733** | 4,203 | > 60 s |
| Random graph, 3 per row | 100K | 300K | 0.003% | **603** | 955 | wrong |
| Random graph, 4 per row | 100K | 400K | 0.004% | **11 s** | 12 s | > 60 s |

Several cores:

| Matrix | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **247** | 1,076 | 7,332 |
| Crossed effects | 100K | 2.0M | 0.02% | **795** | 2,026 | 22 s |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **176** | 279 | > 60 s |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **1,024** | 4,229 | > 60 s |
| Random graph, 3 per row | 100K | 300K | 0.003% | **477** | 913 | wrong |
| Random graph, 4 per row | 100K | 400K | 0.004% | 13 s | **12 s** | > 60 s |

#### comparison

| Package | Chain<br>1,000,000 | Nested effects<br>1,000,000 | 2D grid<br>1,000,000 | 2D SPDE<br>1,000,000 | 3D grid<br>97,000 | Crossed effects<br>100,000 | Irregular mesh<br>140,000 | Typical time<br>vs. selinv |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| **selinv** | **155 ms** | **216 ms** | **730 ms** | **2.5 s** | **1.3 s** | **890 ms** | **408 ms** | 1x |
| selinv, portable build | **153 ms** | **217 ms** | 861 ms | 3.1 s | 2.1 s | 1.2 s | 505 ms | 1.1x |
| TMB | 339 ms | 361 ms | 2.4 s | 14 s | 1.7 s | 2.4 s | 1.4 s | 2.0x |
| mgcv | **159 ms** | **213 ms** | 14 s | > 60 s | 31 s | 32 s | 5.4 s | 11x |
| sparseinv | 255 ms | 460 ms | 54 s | > 60 s | > 60 s | > 60 s | 31 s | 50x |
| LMMsolver | 312 ms | > 60 s | 4.6 s | 25 s | 26 s | > 60 s | 3.2 s | 12x |
| INLA | 3.5 s | 5.0 s | 13 s | 46 s | 15 s | 30 s | 5.1 s | 20x |
| Matrix, `solve(Q)` | too big | too big | too big | too big | too big | too big | too big | mostly fails |
| Dense inverse | too big | too big | too big | too big | too big | too big | too big | mostly fails |

#### comparison diagonal

| Package | Chain<br>1,000,000 | Nested effects<br>1,000,000 | 2D grid<br>1,000,000 | 2D SPDE<br>1,000,000 | 3D grid<br>97,000 | Crossed effects<br>100,000 | Irregular mesh<br>140,000 | Typical time<br>vs. selinv |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| **selinv** | **143 ms** | **197 ms** | **464 ms** | **1.4 s** | **985 ms** | **795 ms** | **247 ms** | 1x |
| TMB | 254 ms | 245 ms | 1.2 s | 6.9 s | 1.1 s | 2.0 s | 1.1 s | 1.8x |
| excursions | 185 ms | > 60 s | 18 s | > 60 s | 41 s | 22 s | 7.3 s | 30x |

#### scenarios best

| Scenario | n | Nonzeros | selinv | selinv portable | TMB | mgcv | sparseinv | LMMsolver | INLA |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100,000 | 300K | 15 ms | 15 ms | 29 ms | **13 ms** | 23 ms | 25 ms | 425 ms |
| Smooth trend (RW2) | 100,000 | 500K | 18 ms | 18 ms | 32 ms | **17 ms** | 35 ms | 37 ms | 484 ms |
| Penalized splines | 50,000 | 1.0M | 35 ms | **26 ms** | 31 ms | 29 ms | 70 ms | 70 ms | 543 ms |
| Nested random effects | 100,002 | 682K | 21 ms | 21 ms | 31 ms | **19 ms** | 47 ms | 7.0 s | 394 ms |
| Crossed random effects | 20,000 | 399K | **71 ms** | **74 ms** | 87 ms | 314 ms | 836 ms | 987 ms | 891 ms |
| Groups + 40 fixed effects | 50,040 | 4.1M | **78 ms** | **78 ms** | 137 ms | 168 ms | 433 ms | 36 s | 748 ms |
| Animal model (pedigree) | 10,000 | 67K | **51 ms** | 71 ms | 140 ms | 1.6 s | 6.8 s | 1.3 s | 1.0 s |
| Spatial grid | 99,856 | 498K | **49 ms** | 56 ms | 177 ms | 575 ms | 2.3 s | 184 ms | 989 ms |
| Spatial mesh (SPDE) | 39,494 | 784K | **78 ms** | 90 ms | 217 ms | 1.2 s | 4.3 s | 469 ms | 1.2 s |
| Space-time | 12,500 | 442K | **125 ms** | 181 ms | 229 ms | 2.4 s | 20 s | 2.0 s | 1.5 s |
| 3D field | 27,000 | 184K | **95 ms** | 132 ms | 263 ms | 2.5 s | 13 s | 1.4 s | 1.5 s |
| Social network | 15,000 | 60K | **56 ms** | 79 ms | 182 ms | 3.0 s | 7.6 s | 2.3 s | 2.4 s |
| US counties (real) | 3,111 | 21K | 2.6 ms | **2.4 ms** | 3.2 ms | 3.7 ms | 9.1 ms | 4.1 ms | 197 ms |
| World 1-degree cells (real) | 15,260 | 127K | 12 ms | **11 ms** | 17 ms | 23 ms | 63 ms | 24 ms | 268 ms |

#### density best

| Share of nonzeros | n | Nonzeros | selinv | TMB | mgcv | LMMsolver | INLA | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1% | 2,000 | 4,000 | **0.31 ms** | 0.51 ms | 0.56 ms | 0.61 ms | 187 ms | 33 ms |
| 0.2% | 2,000 | 8,000 | **1.8 ms** | 3 ms | 13 ms | 7 ms | 202 ms | 33 ms |
| 0.5% | 2,000 | 20K | **10 ms** | 24 ms | 312 ms | 269 ms | 364 ms | 31 ms |
|   2% | 2,000 | 80K | **30 ms** | 92 ms | 1.4 s | 983 ms | 888 ms | **31 ms** |
|  10% | 2,000 | 400K | 41 ms | 121 ms | 2.3 s | 741 ms | 1.2 s | **32 ms** |
|  50% | 2,000 | 2.0M | 48 ms | 63 ms | 2.3 s | 741 ms | 1.7 s | **32 ms** |
| 100% | 2,000 | 4.0M | 66 ms | 51 ms | 2.3 s | 683 ms | 1.4 s | **32 ms** |

#### lead

selinv fastest or within 5%, n >= 10,000: 26 of 30 (others ahead: Time series, AR(1); Smooth trend (RW2); Penalized splines; Nested random effects)

Diagonal: 29 of 30 (others ahead: Penalized splines)

#### cores

| Method | Cores allowed | Kept busy, median | Cases | Lowest gain | Median gain | Best gain | Best case |
|:---|---:|---:|---:|---:|---:|---:|:---|
| selinv | 10 | 3.0 | 23 | 0.86x | 1.27x | 1.67x | 2D SPDE, n = 99,856 |
| selinv portable | 10 | 4.4 | 26 | 1.00x | 2.59x | 3.40x | Random graph, 3 per row, n = 100,000 |
| selinv2011 | 10 | 2.3 | 28 | 0.98x | 1.15x | 1.71x | 2D SPDE, n = 99,856 |
| leftlooking | 10 | 4.6 | 23 | 0.60x | 1.11x | 1.41x | 2D SPDE, n = 99,856 |
| TMB | 10 | 1.0 | 25 | 0.96x | 0.99x | 1.12x | 2D SPDE, n = 1,000,000 |
| INLA | 10 | 1.0 | 40 | 0.98x | 1.00x | 1.14x | nested effects, n = 1,000,003 |
| mgcv | 4 | 1.2 | 26 | 0.80x | 1.00x | 1.25x | 2D grid, n = 1,000,000 |
| Matrix `solve` | 10 | 1.0 | 16 | 0.87x | 1.00x | 1.03x | US counties (real), n = 3,111 |
| dense inverse | 10 | 1.7 | 11 | 0.98x | 1.03x | 1.08x | Social network, n = 15,000 |
| selinv, diagonal | 10 | 4.2 | 22 | 0.79x | 1.39x | 2.14x | 2D SPDE, n = 99,856 |
| TMB, diagonal | 10 | 1.1 | 22 | 0.95x | 0.99x | 1.07x | Random graph, 4 per row, n = 100,000 |
| excursions, diagonal | 4 | 4.0 | 24 | 0.32x | 2.32x | 2.84x | Spatial mesh (SPDE), n = 39,494 |

#### published

| Matrix | n | Default<br>one core | Default<br>ten cores | `selinv2011`<br>one core | `selinv2011`<br>ten cores | `leftlooking`<br>one core | `leftlooking`<br>ten cores |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Chain | 1,000,000 | 156 | 155 | 250 | 251 | 175 | 176 |
| Nested effects | 1,000,003 | 216 | 218 | 329 | 337 | 269 | 268 |
| 2D grid | 1,000,000 | 1,108 | 730 | 1,679 | 1,151 | 1,260 | 1,742 |
| 2D SPDE | 1,000,000 | 3,527 | 2,546 | 6,122 | 4,366 | 3,617 | 2,573 |
| 3D grid | 97,336 | 1,549 | 1,290 | 2,497 | 1,809 | 1,598 | 1,350 |
| Crossed effects | 99,750 | 1,003 | 890 | 61 s | 61 s | 1,043 | 942 |
| Irregular mesh | 136,728 | 566 | 408 | 897 | 637 | 603 | 453 |

#### memory

| Matrix | n | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AR(1) chain | 1,000,000 | 0.7 | 0.7 | 1.7 | 4.1 | 0.8 | 1.2 | 0.9 | – | – |
| nested effects | 1,000,003 | 1.1 | 1.1 | 1.5 | 4.3 | 1.2 | – | 1.4 | – | – |
| 2D grid | 1,000,000 | 3.7 | 3.0 | 6.4 | 6.8 | 7.3 | 2.5 | 4.3 | – | – |
| 2D SPDE | 1,000,000 | 7.9 | 7.9 | 7.7 | 9.1 | – | 9.8 | – | – | – |
| 3D grid | 97,336 | 3.4 | 2.6 | 4.8 | 2.8 | 4.6 | 4.7 | – | – | – |

#### accuracy

* selinv: 4.3e-12
* selinv, pure Rust: 3.7e-12
* selinv2011: 3.6e-12
* leftlooking: 4.3e-12
* TMB: 3.8e-12
* INLA: 4.7e-12
* mgcv: 3.7e-12
* LMMsolver: 3.6e-12
* sparseinv: 2.7e-11
* Matrix solve: 4.5e-13
* dense inverse: 6.4e-13
* selinv, diagonal: 4.3e-12
* TMB, diagonal: 3.8e-12
* excursions, diagonal: 5.1e-12

#### spread

median 1.2%, 90% below 5%
