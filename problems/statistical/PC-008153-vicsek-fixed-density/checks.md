# Reproduction record for PC-8153

Python 3 with NumPy and a C++17 compiler named g++. The script builds strip.cpp in a temporary directory and runs it on one thread.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
4 pressure, core density, boundary density, block SE [0.32778683 2.01837667 1.9832625 ] [0.00046635 0.00160112 0.00175574]
6 pressure, core density, boundary density, block SE [0.32524858 2.02125    1.97108917] [0.00053447 0.00180431 0.00279512]
8 pressure, core density, boundary density, block SE [0.32505825 2.01506667 1.97000833] [0.00099792 0.00278189 0.00509932]
random control [0.32170533 1.99202083 2.018995  ] [0.00090064 0.00373902 0.00545826]
12 pressure, core density, boundary density, block SE [0.324422   2.01199167 1.96459583] [0.00097961 0.00233105 0.00550789]
16 pressure, core density, boundary density, block SE [0.32177742 2.0154875  1.94997167] [0.00128514 0.00196197 0.00749899]
random control [0.31793717 2.0050375  1.99499417] [0.0021422  0.00699757 0.01201366]
24 pressure, core density, boundary density, block SE [0.31952033 2.0128775  1.93923583] [0.00125016 0.00433868 0.00717831]
random control [0.31957958 1.9982175  2.0062425 ] [0.00288026 0.00461685 0.01535211]
32 pressure, core density, boundary density, block SE [0.32289383 2.00567583 1.95288833] [0.00241066 0.00545185 0.01380605]
random control [0.32180192 1.99965333 2.01596667] [0.0020062  0.00453241 0.01158111]
48 pressure, core density, boundary density, block SE [0.32359108 2.00134333 1.96169167] [0.00204016 0.00485839 0.01086809]
random control [0.31952442 1.98320083 2.01313667] [0.00237748 0.00345685 0.01333795]
estimated pressure derivative in core units 0.1530858003010539
from width 4.0 pressure slope 0.02567937791601818 density slope 0.06330901399688674 predicted 0.00969171107398403
from width 8.0 pressure slope 0.02787136077481886 density slope 0.10688019370458826 predicted 0.016361839989598555
from width 12.0 pressure slope 0.015906344827588438 density slope 0.17442896551725123 predicted 0.02670259778189334
```

The sign mechanism is conditional. The finite widths do not prove the infinite-wall asymptotic at noise 0.6. The predicted coefficient is sensitive to the fitting window.
