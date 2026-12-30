"""Reanalysis of the original positive-fraction table and archived run 162."""
import math

def analyze():
    records = [
        ( 60, 0.166667, 0.150356, 0.356061,  400, 142),
        ( 64, 0.166667, 0.164249, 0.847118,  400, 339),
        ( 70, 0.166667, 0.166642, 0.672500,  400, 269),
        ( 72, 0.400000, 0.402117, 0.880000,  400, 352),
        ( 76, 0.142857, 0.197950, 0.790000,  400, 316),
        ( 80, 0.125000, 0.102101, 0.748731,  400, 299),
        ( 84, 0.125000, 0.121427, 0.177945,  400,  71),
        ( 88, 0.058824, 0.058028, 0.245307,  400,  98),
        ( 92, 0.040000, 0.035528, 0.303571,  800, 243),
        ( 96, 0.150000, 0.135361, 0.629114,  800, 503),
        (100, 0.083333, 0.082479, 0.429109,  800, 343),
        (104, 0.060606, 0.062902, 0.394663,  800, 316),
        (108, 0.111111, 0.082011, 0.311167,  800, 249),
        (112, 0.066667, 0.081071, 0.435443,  800, 348),
        (116, 0.015873, 0.007437, 0.028887, 1200,  35),
        (119, 0.013986, 0.007002, 0.069433, 1200,  83),
        (122, 0.008621, 0.007175, 0.017692, 1200,  21),
        (126, 0.023529, 0.024638, 0.077257, 1200,  93),
        (130, 0.020548, 0.022884, 0.140992, 1200, 169),
        (132, 0.094595, 0.092320, 0.288608, 1200, 346),
        (136, 0.007874, 0.006102, 0.085786, 1200, 103),
        (138, 0.124294, 0.131681, 0.496650, 1200, 596),
        (140, 0.021661, 0.024082, 0.104254, 1200, 125),
        (144, 0.035503, 0.036673, 0.220823, 1200, 265),
        (149, 0.039735, 0.040640, 0.184000,  500,  92),
        (150, 0.051282, 0.050770, 0.060000,  500,  30),
        (160, 0.018248, 0.015980, 0.050000,  500,  25),
        (180, 0.034247, 0.030860, 0.128000,  250,  32),
        (200, 0.004202, 0.004260, 0.004000,  250,   1),
        (240, 0.004082, 0.004100, 0.004000,  250,   1),
    ]

    def ols_1d(xs: list[float], ys: list[float]) -> tuple[float, float, float, float]:
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        slope = sxy / sxx
        intercept = my - slope * mx
        rss = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
        se_slope = math.sqrt((rss / (n - 2)) / sxx)
        return intercept, slope, rss, se_slope


    for col in (1,2,3):
        for extra in (False,True):
            data=[(r[0],r[col]) for r in records]+([(360,1/96)] if extra else [])
            n=len(data)
            print('column, include 360, sizes',col,extra,n)
            assert min(y for x,y in data)>0
            for name,tr in [('power',math.log),('exp',float)]:
                a,b,rss,se=ols_1d([tr(x) for x,y in data],[math.log(y) for x,y in data])
                print(name,'log scale, slope, AIC',a,b,n*math.log(rss/n)+4)
                if col==3 and not extra:
                    p=lambda size:math.exp(a+b*tr(size))
                    p0=(1-p(300))**160*(1-p(360))**96*(1-p(400))**96
                    print('random starts only P(0), P(1 at 360,0 elsewhere)',p0,p0*96*p(360)/(1-p(360)))
    print('random hits',[(300,0,160),(360,1,96),(400,0,96)])
    print('basin hopping hits',[(300,1,96),(360,0,96),(400,0,96)])
    print('P <= 1 under p=.01 for 352 random trials',.99**352+352*.01*.99**351)
    print('P = 0 at sizes 300 and 400 only',.99**256)
    print('P <= 1 for 288 hypothetical iid hopping trials',.99**288+288*.01*.99**287)
analyze()
