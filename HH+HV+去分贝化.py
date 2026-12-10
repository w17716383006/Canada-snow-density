from matplotlib import pyplot as plt
from scipy.optimize import root
import math
import pandas as pd
from sklearn import metrics
from scipy.stats import pearsonr 
import random



# 参考论文：基于C波段合成孔径雷达数据的改进干雪密度估计方法
import matplotlib; matplotlib.use('TkAgg')
def get_dielectric(x):  #
    global inc_v, inc_h, tall_v, tall_h,density
    jie = x[0]

    Th = (2 * (jie - math.sin(inc_h) ** 2) ** 0.5) / (math.cos(inc_h) + (jie - math.sin(inc_h) ** 2) ** 0.5)
    Tv=(2*(jie-math.sin(inc_v)**2)**0.5)/((jie*(math.cos(inc_v)**2)+(jie-math.sin(inc_v)**2)**0.5)**2)
    Ah = (math.cos(inc_h) - (jie - math.sin(inc_h) ** 2) ** 0.5) / (math.cos(inc_h) + (jie - math.sin(inc_h) ** 2) ** 0.5)
    Av=(jie-1)*((math.sin(inc_v)**2-jie*(1+math.sin(inc_v)**2))/((jie*math.cos(inc_v)+(jie-math.sin(inc_v)**2)**0.5)**2))
    tall_ap = (abs(tall_v) * abs(tall_h)) ** 0.5
    mod_sg=(0.19-0.088*(abs(Av)/abs(Ah))+0.629*(abs(Tv)**2/abs(Th)**2)*(abs(Ah)**2/abs(Av)**2))/((abs(Tv)/abs(Th))/(abs(Av)/abs(Ah))-0.306)#？？？？？
    return [
          tall_ap - (((tall_h * (abs(Tv) ** 2 / abs(Th) ** 2)) * mod_sg + tall_v) / (
                    (abs(Tv) / abs(Th)) * (mod_sg + 1))), 

        ]
def get_sg(x):  #
    global inc_v, inc_h, tall_v, tall_h,density,jie
    sgv = x[0]
    sgh = x[1]
    Th = (2 * (jie - math.sin(inc_h) ** 2) ** 0.5) / (math.cos(inc_h) + (jie - math.sin(inc_h) ** 2) ** 0.5)
    Tv=(2*(jie-math.sin(inc_v)**2)**0.5)/((jie*(math.cos(inc_v)**2)+(jie-math.sin(inc_v)**2)**0.5)**2)
    Ah = (math.cos(inc_h) - (jie - math.sin(inc_h) ** 2) ** 0.5) / (math.cos(inc_h) + (jie - math.sin(inc_h) ** 2) ** 0.5)
    Av=(jie-1)*((math.sin(inc_v)**2-jie*(1+math.sin(inc_v)**2))/((jie*math.cos(inc_v)+(jie-math.sin(inc_v)**2)**0.5)**2))
    tall_ap = (abs(tall_v) * abs(tall_h)) ** 0.5
    T_ap = (abs(Tv) * abs(Th)) ** 0.5
    sg_ap = (abs(sgv) * abs(sgh)) ** 0.5
    mod_sg=(0.19-0.088*(abs(Av)/abs(Ah))+0.629*(abs(Tv)**2/abs(Th)**2)*(abs(Ah)**2/abs(Av)**2))/((abs(Tv)/abs(Th))/(abs(Av)/abs(Ah))-0.306)
    Dt = (abs(Tv) ** 2 / abs(Th) ** 2)
    Dth = (abs(Tv) / abs(Th))
    Dtv = (abs(Th) / abs(Tv))
    return [
        tall_v + tall_h - ((Dtv + Dth) * tall_ap) - (Tv ** 2) * sgv - (Th ** 2) * sgh + ((Dtv + Dth) * (T_ap ** 2) * sg_ap),
        tall_ap-Dtv*tall_v-(T_ap**2)*sg_ap-Dtv*(Tv**2)*sgv,
        ]


Train = 'HH+HV+剔除离散值.xlsx'

Train = pd.read_excel(Train)
inc_vs = Train['localIncidenceAngles_B']
inc_hs = Train['localIncidenceAngles']
tall_hs = Train['Sigma0_HH_dbs']
tall_vs = Train['Sigma0_HV_dbs']
densitys = Train['density']


density_ = []
Looyenga_snow_density_ = []

sgvs = []
sghs = []
vvs = []
vhs = []
Looyenga_snow_densitys = []
Garbage_lines = []
line_num = 1
for inc_v,inc_h, tall_v, tall_h, density in zip(inc_vs,inc_hs, tall_vs, tall_hs, densitys):
    line_num += 1
    density = density/1000

    tall_v = (10**(tall_v/10)) 
    tall_h = (10**(tall_h/10))
    # print(tall_v,tall_h)
    inc_v = math.radians(inc_v)
    inc_h = math.radians(inc_h)
    print([(1 + 1.5995 * density + 1.861 * density ** 3)], end=" | ")
    # solution = root(get_dielectric, [1.2], method='hybr')
    solution = root(get_dielectric, [(1 + 1.5995 * density + 1.861 * density ** 3)], method='hybr')

    jie=solution.x[0]

    print("jie", jie, end=" | ")
    def Looyenga(x):
        return [jie - 1 - 1.5995 * x[0] - 1.861 * x[0] ** 3]
    Looyenga_snow_density = root(Looyenga, density, method='hybr').x[0]
    print("density", density, end=" | ")
    print("Loo_density", Looyenga_snow_density)
    density = density * 1000
    Looyenga_snow_density = Looyenga_snow_density * 1000
    density_.append(density)
    Looyenga_snow_density_.append(Looyenga_snow_density)

    #--------------------------------------
    solution2 = root(get_sg, [tall_v, tall_h], method='hybr')
    sgv=solution2.x[0]
    sgh=solution2.x[1]
    if tall_v<sgv:
        sgv=tall_v
    if tall_h<sgh:
        sgh=tall_h


    vv =tall_v-(tall_v**2)*sgv
    hh = tall_h-(tall_h**2)*sgh
    try:  
        vv = 10*math.log10(vv)
        hh = 10*math.log10(hh)
    except Exception :
        vv=0
        hh=0
    finally:
        vvs.append(vv)
        vhs.append(hh)
    try:  
        sgv = 10*math.log10(sgv)
        sgh = 10*math.log10(sgh)
    except Exception :
        sgv=0
        sgh=0
    finally:
        sgvs.append(sgv)
        sghs.append(sgh)
    # #---------------------------------------


Data = pd.DataFrame()

Data["latitude"] = Train['latitude']
Data["longitude"] = Train['longitude']
Data['Sigma_T_HH']=tall_hs
Data["Sigma_sg_HH"] = sghs
Data["Sigma_V_HH"] = vhs
Data['Sigma_T_HV']=tall_vs
Data["Sigma_sg_HV"] = sgvs
Data["Sigma_V_HV"] = vvs
Data["localIncidenceAngles"] = Train['localIncidenceAngles']
Data["localIncidenceAngles_B"] = Train['localIncidenceAngles_B']
Data["density"] = Train['density']
Data["date"] = Train['date']

Data.to_excel(
    excel_writer="HH+HV+剔除离散值+分离后.xlsx",
    index=False,
)







