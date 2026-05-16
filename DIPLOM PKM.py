import tkinter as tk
from tkinter import ttk, messagebox
import threading
import math
import random
import time
import statistics
from typing import Optional

try:
    import matplotlib
    matplotlib.use("TkAgg")
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    HAS_MPL = True
except ImportError:
    HAS_MPL = False

COMPONENTS = [
    {"group":"Матриця",   "name": "Епоксидна смола ЕД-20",   "key":"x1","lo":300,"hi":600,"price":85},
    {"group":"Матриця",   "name": "Затверджувач ПЕПА",        "key":"x2","lo":50, "hi":150,"price":42},
    {"group":"Матриця",   "name": "Прискорювач ДМА",          "key":"x3","lo":0,  "hi":30, "price":180},
    {"group":"Матриця",   "name": "Розріджувач ДЕГ-1",        "key":"x4","lo":0,  "hi":80, "price":38},
    {"group":"Армування", "name": "Скловолокно EW-300",       "key":"x5","lo":200,"hi":500,"price":68},
    {"group":"Армування", "name": "Вуглецеве мікроволокно",   "key":"x6","lo":0,  "hi":100,"price":420},
    {"group":"Армування", "name": "Арамідне волокно SVM",     "key":"x7","lo":0,  "hi":80, "price":350},
    {"group":"Добавки",   "name": "Вогнезахисний агент АДФ",  "key":"x8","lo":0,  "hi":60, "price":95},
    {"group":"Добавки",   "name": "Наповнювач аеросил",       "key":"x9","lo":0,  "hi":50, "price":120},
    {"group":"Добавки",   "name": "Адгезив (силан)",          "key":"x10","lo":0, "hi":20, "price":280},
    {"group":"Добавки",   "name": "Антиадгезив PTFE",         "key":"x11","lo":0, "hi":15, "price":310},
]
NDIM = len(COMPONENTS)
LO = [c["lo"] for c in COMPONENTS]
HI = [c["hi"] for c in COMPONENTS]

TECH_DEFAULTS = {
    "T_pol": 140.0,
    "P_con": 1.0,
    "tau_h": 4.0,
}

REQUIREMENTS = [
    {"key":"sigma_t", "name":"Міцність при розтягуванні, МПа",   "rule":"min", "value":220},
    {"key":"sigma_c", "name":"Міцність при стисканні, МПа",       "rule":"min", "value":180},
    {"key":"tau",     "name":"Міжшарова зсувна міцність, МПа",    "rule":"min", "value":35},
    {"key":"E_mod",   "name":"Модуль пружності, ГПа",             "rule":"min", "value":35},
    {"key":"por",     "name":"Пористість матриці, %",             "rule":"max", "value":2.0},
    {"key":"conv",    "name":"Ступінь конверсії, %",              "rule":"min", "value":96},
    {"key":"density", "name":"Густина, г/см³",                    "rule":"max", "value":1.95},
    {"key":"Tg",      "name":"Температура склування Tg, °C",     "rule":"min", "value":120},
]

def compute_properties(x: list, tech: dict) -> dict:

    sm    = x[0]   # епоксидна смола
    hard  = x[1]   # затверджувач
    acc   = x[2]   # прискорювач
    dil   = x[3]   # розріджувач
    glass = x[4]   # скловолокно
    carb  = x[5]   # вуглецеве волокно
    aram  = x[6]   # арамід
    fire  = x[7]   # вогнезахист
    fill  = x[8]   # аеросил
    adh   = x[9]   # адгезив
    anti  = x[10]  # антиадгезив

    total = sum(x) or 1.0
    fiber_total = glass + carb + aram

    vf       = max(0.05, min(0.70, fiber_total / total))
    vf_carb  = carb  / (fiber_total + 1e-6)        # частка вуглецевого
    vf_aram  = aram  / (fiber_total + 1e-6)        # частка араміду
    vf_glass = glass / (fiber_total + 1e-6)        # частка скла

    stoich = max(0.4, min(2.5, hard / (sm * 0.22 + 1e-6)))

    T_pol = tech["T_pol"]; P_con = tech["P_con"]; tau_h = tech["tau_h"]
    T_factor = 1 + 0.15 * math.sin((T_pol - 140) * math.pi / 80)
    P_factor = 1 + 0.10 * (P_con - 0.5) / 1.0
    tau_factor = 1 - math.exp(-tau_h / 3.0)

    conv = min(99.5, (88 + 9 * min(1, stoich) + acc * 0.18) * tau_factor * T_factor)


    fiber_strength = (135 * vf_glass + 320 * vf_carb + 220 * vf_aram) * vf
    adh_boost = 1 + 0.25 * (1 - math.exp(-adh / 8))
    stoich_pen = 1 - 0.18 * abs(stoich - 1) - 0.05 * math.sin(stoich * 4)
    anti_pen = 1 - anti * 0.012

    sigma_t = max(0.0, (45 + fiber_strength) * adh_boost * stoich_pen
                  * anti_pen * conv / 97 * P_factor)
    sigma_c = max(0.0, (40 + 0.78 * fiber_strength) * adh_boost
                  * stoich_pen * conv / 97)
    tau     = max(0.0, (6  + 75  * vf - 12 * abs(stoich - 1)) * adh_boost
                  * (1 + acc * 0.008))
    E_mod = (3.5 + 70*vf_glass*vf + 230*vf_carb*vf + 90*vf_aram*vf) * adh_boost

    por = max(0.1, 4.5 - 2.5*vf - 0.6*(conv/97) + dil*0.018
              + 0.3 * math.sin(stoich * 6) - P_con * 0.4)
    por = max(0.1, por)

    rho_matrix = 1.18; rho_glass = 2.55; rho_carb = 1.78; rho_aram = 1.45
    density = ((sm + hard + acc + dil + fire + fill + adh) * rho_matrix +
               glass * rho_glass + carb * rho_carb + aram * rho_aram) / total
    density *= (1 - por / 100)

    Tg = 95 + 30 * stoich_pen + (T_pol - 100) * 0.15 + adh * 0.8 - dil * 0.3
    Tg = max(60, Tg)

    heat_bal = (sm * 0.44 + acc * 0.18 - dil * 0.09 + fire * 0.05) * 9.5
    mat_bal  = total - 1000.0

    return {
        "sigma_t":sigma_t, "sigma_c":sigma_c, "tau":tau, "E_mod":E_mod,
        "por":por, "conv":conv, "density":density, "Tg":Tg,
        "vf":vf, "vf_carb":vf_carb, "vf_aram":vf_aram, "vf_glass":vf_glass,
        "stoich":stoich, "heat_bal":heat_bal, "mat_bal":mat_bal,
    }

def objective(x: list, prices: list, tech: dict) -> float:
    cost = sum(x[i] * prices[i] for i in range(NDIM))

    pen = 0.0
    for i, c in enumerate(COMPONENTS):
        if x[i] < c["lo"]: pen += (c["lo"] - x[i]) ** 2 * 12
        if x[i] > c["hi"]: pen += (x[i] - c["hi"]) ** 2 * 12

    p = compute_properties(x, tech)
    if p["sigma_t"] < 220: pen += (220 - p["sigma_t"]) * 80
    if p["sigma_c"] < 180: pen += (180 - p["sigma_c"]) * 80
    if p["tau"]     < 35:  pen += (35  - p["tau"])     * 150
    if p["E_mod"]   < 35:  pen += (35  - p["E_mod"])   * 200
    if p["por"]     > 2.0: pen += (p["por"] - 2.0)     * 300
    if p["conv"]    < 96:  pen += (96   - p["conv"])   * 30
    if p["density"] > 1.95:pen += (p["density"]-1.95)  * 800
    if p["Tg"]      < 120: pen += (120  - p["Tg"])     * 25


    multimodal = 0.0
    optimum_shift = [-0.20, -0.15,  0.10,  0.05, -0.10,
                     -0.20, -0.20,  0.10,  0.10, -0.10,  0.10]
    for i in range(NDIM):
        z = ((x[i] - LO[i]) / max(1, HI[i] - LO[i]) - 0.5 - optimum_shift[i]) * 10
        multimodal += 1.0 * z * z + 200.0 * (1 - math.cos(2 * math.pi * z))


    couplings = [(0, 1), (4, 5), (4, 6), (1, 2), (3, 9),
                 (5, 7), (8, 10), (0, 4), (1, 5), (2, 8)]
    for i, j in couplings:
        ni = ((x[i] - LO[i]) / max(1, HI[i] - LO[i]) - 0.5 - optimum_shift[i]) * 6
        nj = ((x[j] - LO[j]) / max(1, HI[j] - LO[j]) - 0.5 - optimum_shift[j]) * 6
        multimodal += 90.0 * (1 - math.cos(ni) * math.cos(nj))

    return cost / 100.0 + pen + multimodal


def initial_x():
    return [round((c["lo"] + c["hi"]) / 2, 1) for c in COMPONENTS]

class HIPSO:
    def __init__(self, params, prices, tech, callback=None, stop_event=None):
        self.p = params; self.prices = prices; self.tech = tech
        self.cb = callback; self.stop = stop_event
        self.F = lambda x: objective(x, self.prices, self.tech)
        self.history_best = []
        self.history_avg = []

    def _rand_x(self):
        return [random.uniform(LO[d], HI[d]) for d in range(NDIM)]

    def _rand_v(self):
        return [(HI[d]-LO[d])*(random.random()*2-1)*0.10 for d in range(NDIM)]

    def _clamp(self, x):
        return [max(LO[d], min(HI[d], x[d])) for d in range(NDIM)]

    def _dist(self, a, b):
        return math.sqrt(sum((a[d]-b[d])**2 for d in range(NDIM)))

    def _refresh(self, group_of, Pb, PbF, M, GbGX, GbGF):
        for m in range(M):
            GbGX[m] = None; GbGF[m] = float("inf")
        for i, m in enumerate(group_of):
            if PbF[i] < GbGF[m]:
                GbGF[m] = PbF[i]; GbGX[m] = Pb[i][:]

    def run(self):
        p = self.p
        nPop, M, z, f, cmax = p["nPop"], p["nGroups"], p["z"], p["f"], p["cmax"]
        a, b, c, pmut, max_iter = p["a"], p["b"], p["c"], p["pmut"], p["maxIter"]

        #  Крок 1: Ініціалізація рою з поділом на M груп
        X   = [self._rand_x() for _ in range(nPop)]
        V   = [self._rand_v() for _ in range(nPop)]
        Pb  = [x[:] for x in X]
        PbF = [self.F(x) for x in X]                     # Крок 2: оцінка
        group_of = [i % M for i in range(nPop)]
        GbGX = [None]*M; GbGF = [float("inf")]*M; losses = [0]*M

        best_f = min(PbF)
        best_x = Pb[PbF.index(best_f)][:]
        self._refresh(group_of, Pb, PbF, M, GbGX, GbGF)
        stagnation = 0
        last_best = best_f

        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break

            # Крок 3: Ройовий пошук
            for i in range(nPop):
                m = group_of[i]
                gbm = GbGX[m] if GbGX[m] else best_x
                for d in range(NDIM):
                    u1, u2 = random.random(), random.random()
                    V[i][d] = (a * V[i][d]
                             + b * u1 * (Pb[i][d] - X[i][d])
                             + c * u2 * (gbm[d]   - X[i][d]))
                    vmax = (HI[d] - LO[d]) * 0.25
                    V[i][d] = max(-vmax, min(vmax, V[i][d]))
                    X[i][d] += V[i][d]
                    #  Крок 4.2: відбиття від меж
                    if X[i][d] < LO[d]:
                        X[i][d] = LO[d];  V[i][d] = -V[i][d]/2
                    elif X[i][d] > HI[d]:
                        X[i][d] = HI[d];  V[i][d] = -V[i][d]/2

                fi = self.F(X[i])
                if fi < PbF[i]: PbF[i] = fi; Pb[i] = X[i][:]
                if fi < best_f: best_f = fi; best_x = X[i][:]

            # Крок 5: імунне стиснення

            if it % z == 0:
                for m in range(M):
                    mem = [i for i, g in enumerate(group_of) if g == m]
                    if len(mem) < 2: continue
                    mem.sort(key=lambda i: PbF[i])
                    leader = mem[0]
                    # адаптивний радіус стиснення
                    Rsup = math.sqrt(NDIM)/(len(mem)*M*2*(1+it))
                    #  дисперсія мутації
                    sigma_factor = max(0.05, math.sqrt(pmut/max(1-pmut,1e-3)*(len(mem)-1)))
                    span = [HI[d]-LO[d] for d in range(NDIM)]
                    for k in mem[1:]:
                        #  якщо ближче ніж Rsup — мутувати
                        norm_dist = math.sqrt(sum(((X[k][d]-X[leader][d])/span[d])**2
                                                  for d in range(NDIM)))/math.sqrt(NDIM)
                        if norm_dist < Rsup * 5:
                            X[k] = self._clamp([
                                X[leader][d] + (random.random()*2-1)*span[d]*0.05*sigma_factor
                                for d in range(NDIM)
                            ])
                            V[k] = self._rand_v()
                            fk = self.F(X[k])
                            PbF[k] = fk; Pb[k] = X[k][:]
                            if fk < best_f: best_f = fk; best_x = X[k][:]

            # Крок 6: змаг між груп (кожні f ітерацій)
            if it % f == 0 and M > 1:
                self._refresh(group_of, Pb, PbF, M, GbGX, GbGF)
                order = sorted(range(M), key=lambda mm: GbGF[mm])
                losses[order[0]] = 0
                losses[order[-1]] += 1

                # Крок 7: розпуск аутсайдера
                if losses[order[-1]] >= cmax and M > 1:
                    keep = order[:-1]; loser = order[-1]
                    remap = {g: idx for idx, g in enumerate(keep)}
                    for i in range(nPop):
                        if group_of[i] == loser:
                            best_g, best_d = keep[0], float("inf")
                            for mg in keep:
                                if GbGX[mg] is None: continue
                                d = self._dist(X[i], GbGX[mg])
                                if d < best_d: best_d = d; best_g = mg
                            group_of[i] = remap[best_g]
                        else:
                            group_of[i] = remap.get(group_of[i], 0)
                    M     = len(keep)
                    GbGX  = [GbGX[g]  for g in keep]
                    GbGF  = [GbGF[g]  for g in keep]
                    losses = [losses[g] for g in keep]

            if it < int(0.70 * max_iter) and abs(best_f - last_best) < 1e-6:
                stagnation += 1
                if stagnation > 30:
                    # Перезапустити 20% найгірших агентів
                    order_idx = sorted(range(nPop), key=lambda i: -PbF[i])
                    for i in order_idx[:nPop // 5]:
                        X[i] = self._rand_x()
                        V[i] = self._rand_v()
                        PbF[i] = self.F(X[i])
                        Pb[i] = X[i][:]
                    stagnation = 0
            else:
                stagnation = 0
                last_best = best_f

            avg_f = sum(PbF)/len(PbF)
            self.history_best.append(best_f)
            self.history_avg.append(avg_f)
            if self.cb: self.cb(it, best_f, avg_f, M, best_x[:])

        # Крок 9: повернути найкраще знайдене рішення
        return best_x, best_f
# GA
class GA:
    def __init__(self, params, prices, tech, callback=None, stop_event=None):
        self.p = params; self.prices = prices; self.tech = tech
        self.cb = callback; self.stop = stop_event
        self.F = lambda x: objective(x, self.prices, self.tech)
        self.history_best = []; self.history_avg = []

    def _rand_x(self):
        return [random.uniform(LO[d], HI[d]) for d in range(NDIM)]

    def _clamp(self, x):
        return [max(LO[d], min(HI[d], x[d])) for d in range(NDIM)]

    def _tournament(self, pop, fits, k=3):
        cand = random.sample(range(len(pop)), k)
        return pop[min(cand, key=lambda i: fits[i])][:]

    def _crossover(self, a, b):
        alpha = random.random()
        return [alpha*a[d] + (1-alpha)*b[d] for d in range(NDIM)]

    def _mutate(self, x, rate, sigma_frac=0.10):
        for d in range(NDIM):
            if random.random() < rate:
                x[d] += random.gauss(0, (HI[d]-LO[d])*sigma_frac)
        return self._clamp(x)

    def run(self):
        p = self.p; nPop, max_iter = p["nPop"], p["maxIter"]
        pmut = p.get("pmut", 0.10)
        elite = max(2, nPop // 20)

        pop  = [self._rand_x() for _ in range(nPop)]
        fits = [self.F(x) for x in pop]
        best_f = min(fits); best_x = pop[fits.index(best_f)][:]

        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            order = sorted(range(nPop), key=lambda i: fits[i])
            new_pop = [pop[i][:] for i in order[:elite]]
            while len(new_pop) < nPop:
                p1 = self._tournament(pop, fits)
                p2 = self._tournament(pop, fits)
                child = self._mutate(self._crossover(p1, p2), pmut)
                new_pop.append(child)
            pop = new_pop
            fits = [self.F(x) for x in pop]
            cur_best = min(fits)
            if cur_best < best_f:
                best_f = cur_best; best_x = pop[fits.index(cur_best)][:]
            self.history_best.append(best_f)
            self.history_avg.append(sum(fits)/len(fits))
            if self.cb: self.cb(it, best_f, sum(fits)/len(fits), 1, best_x[:])
        return best_x, best_f


#PSO
class PSO:
    def __init__(self, params, prices, tech, callback=None, stop_event=None):
        self.p = params; self.prices = prices; self.tech = tech
        self.cb = callback; self.stop = stop_event
        self.F = lambda x: objective(x, self.prices, self.tech)
        self.history_best = []; self.history_avg = []

    def run(self):
        p = self.p; nPop, max_iter = p["nPop"], p["maxIter"]
        c1 = c2 = 1.5; w = 0.7

        X = [[random.uniform(LO[d], HI[d]) for d in range(NDIM)] for _ in range(nPop)]
        V = [[(HI[d]-LO[d])*(random.random()*2-1)*0.1 for d in range(NDIM)] for _ in range(nPop)]
        Pb = [x[:] for x in X]
        PbF = [self.F(x) for x in X]
        best_f = min(PbF); best_x = Pb[PbF.index(best_f)][:]

        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            for i in range(nPop):
                for d in range(NDIM):
                    r1, r2 = random.random(), random.random()
                    V[i][d] = (w*V[i][d]
                             + c1*r1*(Pb[i][d] - X[i][d])
                             + c2*r2*(best_x[d] - X[i][d]))
                    X[i][d] += V[i][d]
                    if X[i][d] < LO[d]: X[i][d] = LO[d]; V[i][d] = -V[i][d]/2
                    elif X[i][d] > HI[d]: X[i][d] = HI[d]; V[i][d] = -V[i][d]/2
                fi = self.F(X[i])
                if fi < PbF[i]: PbF[i] = fi; Pb[i] = X[i][:]
                if fi < best_f: best_f = fi; best_x = X[i][:]
            self.history_best.append(best_f)
            self.history_avg.append(sum(PbF)/len(PbF))
            if self.cb: self.cb(it, best_f, sum(PbF)/len(PbF), 1, best_x[:])
        return best_x, best_f



#  SA  (Simulated Annealing)

class SA:
    def __init__(self, params, prices, tech, callback=None, stop_event=None):
        self.p = params; self.prices = prices; self.tech = tech
        self.cb = callback; self.stop = stop_event
        self.F = lambda x: objective(x, self.prices, self.tech)
        self.history_best = []; self.history_avg = []

    def run(self):
        p = self.p; max_iter = p["maxIter"]
        T0 = 1500.0; alpha = 0.995

        x = [random.uniform(LO[d], HI[d]) for d in range(NDIM)]
        f = self.F(x)
        best_x, best_f = x[:], f
        T = T0
        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            x_new = []
            for d in range(NDIM):
                step = (HI[d]-LO[d]) * 0.1 * (T/T0)
                x_new.append(max(LO[d], min(HI[d], x[d] + random.gauss(0, step))))
            f_new = self.F(x_new)
            df = f_new - f
            if df < 0 or random.random() < math.exp(-df / max(T, 1e-9)):
                x = x_new; f = f_new
                if f < best_f: best_f = f; best_x = x[:]
            T *= alpha
            self.history_best.append(best_f)
            self.history_avg.append(f)
            if self.cb: self.cb(it, best_f, f, 1, best_x[:])
        return best_x, best_f

FIBERS = [
    # name,                       E МПа,   μ,    σ* МПа,  ρ г/см³, G МПа,  price грн/кг
    {"name":"Скло E",             "E":  72e3, "mu":0.22, "sigma":2400, "rho":2.55, "G": 30e3, "price":  90},
    {"name":"Скло S",             "E":  87e3, "mu":0.22, "sigma":4500, "rho":2.49, "G": 35e3, "price": 240},
    {"name":"Кевлар-49 (арамід)", "E": 130e3, "mu":0.36, "sigma":3000, "rho":1.45, "G": 12e3, "price": 950},
    {"name":"Вуглець HS",         "E": 240e3, "mu":0.28, "sigma":4900, "rho":1.78, "G": 50e3, "price":1450},
    {"name":"Вуглець HM",         "E": 400e3, "mu":0.28, "sigma":2400, "rho":1.86, "G": 60e3, "price":2800},
    {"name":"Бор",                "E": 400e3, "mu":0.20, "sigma":3500, "rho":2.55, "G":165e3, "price":7500},
]

MATRICES = [
    # name,                       E МПа,  μ,    Tg°C, σ* МПа, ρ г/см³, τ12* МПа, price грн/кг
    {"name":"Поліестер",          "E":3000, "mu":0.38, "Tg": 85,  "sigma":55,  "rho":1.20, "tau":45, "price":  85},
    {"name":"Епоксид ЕД-20",      "E":3500, "mu":0.35, "Tg":125,  "sigma":80,  "rho":1.18, "tau":70, "price": 180},
    {"name":"Вініл-естер",        "E":3500, "mu":0.36, "Tg":110,  "sigma":70,  "rho":1.15, "tau":60, "price": 220},
    {"name":"Фенол-формальд.",    "E":4000, "mu":0.34, "Tg":200,  "sigma":70,  "rho":1.30, "tau":65, "price": 150},
    {"name":"PEEK",               "E":3700, "mu":0.40, "Tg":143,  "sigma":100, "rho":1.32, "tau":95, "price":3500},
    {"name":"Ціанат-естер",       "E":3100, "mu":0.36, "Tg":250,  "sigma":85,  "rho":1.20, "tau":75, "price":1200},
    {"name":"Поліімід BMI",       "E":4500, "mu":0.36, "Tg":280,  "sigma":85,  "rho":1.32, "tau":80, "price":2100},
]
N_FIBERS = len(FIBERS)
N_MATRICES = len(MATRICES)
STANDARD_ANGLES = [15.0, 30.0, 45.0, 60.0, 75.0]

def snap_angle(phi_cont: float) -> float:
    return min(STANDARD_ANGLES, key=lambda a: abs(a - phi_cont))

LAYUP_NDIM = 7
LAYUP_LO = [0.0,   0.0,   0.0,   0.40, 15.0,  0.0,           0.0]
LAYUP_HI = [12.0,  12.0,  6.0,   0.70, 75.0,  N_FIBERS-1.0,  N_MATRICES-1.0]


def derive_material_props(fiber_idx, matrix_idx, Vf, k_safety):

    fb = FIBERS[fiber_idx]
    mt = MATRICES[matrix_idx]

    Ev = fb["E"]; Em = mt["E"]
    mu_v = fb["mu"]; mu_m = mt["mu"]
    Gv = fb["G"]; Gm = Em / (2 * (1 + mu_m))

    E1 = Ev * Vf + Em * (1 - Vf)
    E2 = (Em * Ev) / max(Em * Vf + Ev * (1 - Vf), 1e-9)
    mu12 = mu_v * Vf + mu_m * (1 - Vf)
    G12 = (Gm * Gv) / max(Gm * Vf + Gv * (1 - Vf), 1e-9)

    rho_compos = fb["rho"] * Vf + mt["rho"] * (1 - Vf)

    k = max(1.0, k_safety)
    sigma1_allow = fb["sigma"] * Vf / k
    sigma2_allow = mt["sigma"] / k
    tau12_allow  = mt["tau"]  / k

    return {
        "Ev": Ev, "Em": Em, "mu_v": mu_v, "mu_m": mu_m,
        "E1": E1, "E2": E2, "mu12": mu12, "G12": G12,
        "rho_compos": rho_compos,
        "sig1_allow": sigma1_allow, "sig2_allow": sigma2_allow,
        "tau12_allow": tau12_allow,
        "Tg_matrix": mt["Tg"],
        "fiber_name": fb["name"], "matrix_name": mt["name"],
    }


def fiber_layup_analysis(z: list, props: dict) -> dict:

    d1, d2, d_pm, Vf, phi_deg_raw, fi_cont, mi_cont = z
    d3 = d_pm
    d4 = d_pm

    phi_deg = snap_angle(phi_deg_raw)

    fi = max(0, min(N_FIBERS-1, int(round(fi_cont))))
    mi = max(0, min(N_MATRICES-1, int(round(mi_cont))))

    mat = derive_material_props(fi, mi, Vf, props["k_safety"])
    Ev = mat["Ev"]; Em = mat["Em"]
    mu_v = mat["mu_v"]; mu_m = mat["mu_m"]
    E1 = mat["E1"]; E2 = mat["E2"]
    mu12 = mat["mu12"]; G12 = mat["G12"]

    Nx = props["Nx"]; Ny = props["Ny"]; qxy = props["qxy"]
    t_layer = props["t_layer"]
    T_max = props["T_max"]

    delta_total = d1 + d2 + d3 + d4
    if delta_total < 1e-6:
        return {"valid": False, "reason": "Загальна товщина = 0",
                "fiber_name": mat["fiber_name"], "matrix_name": mat["matrix_name"]}

    mu21 = mu12 * E2 / E1

    denom = max(1e-9, 1 - mu12 * mu21)
    Ē1 = E1 / denom
    Ē2 = E2 / denom

    phi = math.radians(phi_deg)
    sphi, cphi = math.sin(phi), math.cos(phi)
    s2, c2 = sphi*sphi, cphi*cphi
    s4, c4 = s2*s2, c2*c2
    sin2phi_sq = math.sin(2*phi)**2
    cos2phi_sq = math.cos(2*phi)**2
    sc2 = s2 * c2
    s4c4 = s4 + c4

    d34 = d3 + d4

    B11 = (d1*Ē1 + d2*Ē2 +
           d34 * (Ē1*c4 + 2*Ē1*mu21*sc2 + Ē2*s4 + G12*sin2phi_sq))
    B22 = (d1*Ē2 + d2*Ē1 +
           d34 * (Ē1*s4 + 2*Ē1*mu21*sc2 + Ē2*c4 + G12*sin2phi_sq))
    B33 = (G12*(d1+d2) +
           d34 * ((Ē1+Ē2-2*Ē1*mu21)*sc2 + G12*cos2phi_sq))
    B12 = (Ē1*mu21*(d1+d2) +
           d34 * ((Ē1+Ē2)*sc2 + Ē1*mu21*s4c4 - G12*sin2phi_sq))

    Ex = (1.0/delta_total) * (B11 - B12*B12/max(B22, 1e-9))
    Ey = (1.0/delta_total) * (B22 - B12*B12/max(B11, 1e-9))
    Gxy = B33 / delta_total
    mu_xy = B12 / max(B22, 1e-9)
    mu_yx = B12 / max(B11, 1e-9)

    sig_x = Nx / delta_total
    sig_y = Ny / delta_total
    tau_xy = qxy / delta_total

    eps_x = sig_x/max(Ex,1e-9) - mu_yx * sig_y/max(Ey,1e-9)
    eps_y = -mu_xy * sig_x/max(Ex,1e-9) + sig_y/max(Ey,1e-9)
    gamma_xy = tau_xy / max(Gxy, 1e-9)

    layer_thresh = t_layer * 0.5
    layer_angles_deg = [0.0, 90.0, +phi_deg, -phi_deg]
    layer_thicknesses = [d1, d2, d3, d4]
    layers = []
    sig1_allow = mat["sig1_allow"]
    sig2_allow = mat["sig2_allow"]
    tau12_allow = mat["tau12_allow"]

    for i, ang_deg in enumerate(layer_angles_deg):
        thickness_i = layer_thicknesses[i]
        is_empty = thickness_i < layer_thresh
        ang = math.radians(ang_deg)
        s, c = math.sin(ang), math.cos(ang)
        eps1 = eps_x*c*c + eps_y*s*s + gamma_xy*s*c
        eps2 = eps_x*s*s + eps_y*c*c - gamma_xy*s*c
        gamma12 = (eps_y - eps_x)*math.sin(2*ang) + gamma_xy*math.cos(2*ang)
        sig1 = Ē1 * (eps1 + mu21*eps2)
        sig2 = Ē2 * (eps2 + mu12*eps1)
        tau12 = G12 * gamma12

        if is_empty:
            n_layers_i = 0
            thickness_i = 0.0
        else:
            n_layers_i = max(1, math.ceil(thickness_i / t_layer))

        layers.append({
            "i": i+1, "angle_deg": ang_deg, "delta": thickness_i,
            "n_layers": n_layers_i, "is_empty": is_empty,
            "eps1": eps1, "eps2": eps2, "gamma12": gamma12,
            "sig1": sig1, "sig2": sig2, "tau12": tau12,
            "sig1_margin": (float("inf") if is_empty else sig1_allow - abs(sig1)),
            "sig2_margin": (float("inf") if is_empty else sig2_allow - abs(sig2)),
            "tau12_margin": (float("inf") if is_empty else tau12_allow - abs(tau12)),
        })

    delta_total_eff = sum(L["delta"] for L in layers)
    n_total = sum(L["n_layers"] for L in layers)
    mass_per_area = delta_total_eff * mat["rho_compos"]
    mass_kg_m2 = mass_per_area * 10.0

    Tg_required = T_max + 30.0
    Tg_margin = mat["Tg_matrix"] - Tg_required

    return {
        "valid": True,
        "delta_total": delta_total_eff,
        "delta_total_raw": delta_total,
        "n_total": n_total,
        "mass_kg_m2": mass_kg_m2,
        "rho_compos": mat["rho_compos"],
        "fiber_idx": fi, "matrix_idx": mi,
        "fiber_name": mat["fiber_name"],
        "matrix_name": mat["matrix_name"],
        "Tg_matrix": mat["Tg_matrix"],
        "Tg_margin": Tg_margin,
        "Ev": Ev, "Em": Em, "E1": E1, "E2": E2,
        "mu_v": mu_v, "mu_m": mu_m, "mu12": mu12, "mu21": mu21, "G12": G12,
        "E1_bar": Ē1, "E2_bar": Ē2,
        "B11": B11, "B22": B22, "B33": B33, "B12": B12,
        "Ex": Ex, "Ey": Ey, "Gxy": Gxy, "mu_xy": mu_xy, "mu_yx": mu_yx,
        "sig1_allow": sig1_allow, "sig2_allow": sig2_allow,
        "tau12_allow": tau12_allow,
        "sig_x": sig_x, "sig_y": sig_y, "tau_xy": tau_xy,
        "eps_x": eps_x, "eps_y": eps_y, "gamma_xy": gamma_xy,
        "layers": layers,
        "Vf": Vf, "phi_deg": phi_deg,
    }


def objective_layup(z: list, props: dict) -> float:
    pen_bounds = 0.0
    for i in range(LAYUP_NDIM):
        if z[i] < LAYUP_LO[i]: pen_bounds += (LAYUP_LO[i] - z[i])**2 * 1000
        if z[i] > LAYUP_HI[i]: pen_bounds += (z[i] - LAYUP_HI[i])**2 * 1000

    res = fiber_layup_analysis(z, props)
    if not res["valid"]:
        return 1e6 + pen_bounds

    obj = res["mass_kg_m2"]

    pen_temp = 0.0
    if res["Tg_margin"] < 0:
        pen_temp = (-res["Tg_margin"]) * 5.0 + 50.0

    pen_balance = 0.0
    Ex = res["Ex"]; Ey = res["Ey"]
    Nx = props["Nx"]; Ny = props["Ny"]
    if Ex > 1e-6 and Ey > 1e-6 and Nx > 1e-6 and Ny > 1e-6:
        imbalance = math.log((Ex * Ny) / (Ey * Nx))
        pen_balance = 30.0 * imbalance * imbalance

    pen_quasi = 0.0
    t_layer = props["t_layer"]
    Nx_eff = max(Nx, 1e-9)
    Ny_eff = max(Ny, 1e-9)
    r_load = max(Nx_eff, Ny_eff) / min(Nx_eff, Ny_eff)
    is_symmetric = (Nx > 1e-6 and Ny > 1e-6) and r_load < 1.15
    if is_symmetric:
        phi_d = res["phi_deg"]
        d_0  = res["layers"][0]["delta"]
        d_90 = res["layers"][1]["delta"]
        d_pm = z[2]
        pen_quasi += ((phi_d - 45.0) / 30.0) ** 2 * 80.0
        d_max1 = max(d_0, d_90, 0.01)
        pen_quasi += ((d_0 - d_90) / d_max1) ** 2 * 40.0
        d_max2 = max(d_0, d_pm, 0.01)
        pen_quasi += ((d_0 - d_pm) / d_max2) ** 2 * 60.0
        d_max3 = max(d_90, d_pm, 0.01)
        pen_quasi += ((d_90 - d_pm) / d_max3) ** 2 * 60.0
        if d_pm < t_layer * 0.5 and (d_0 > t_layer or d_90 > t_layer):
            pen_quasi += 80.0 + 100.0 * (d_0 + d_90)

    pen_no_90 = 0.0
    d_90 = z[1]
    if Ny > 50.0 and d_90 < t_layer * 0.5:

        pen_no_90 = 200.0 + Ny * 0.05

    pen_half = 0.0
    for i in range(3):
        d = z[i]
        if t_layer*0.5 < d < t_layer:
            pen_half += 1.0 * (1 - 2*abs(d - 0.75*t_layer)/t_layer)

    target = 0.985
    s1a = res["sig1_allow"]; s2a = res["sig2_allow"]; t12a = res["tau12_allow"]
    pen_strength = 0.0
    for L in res["layers"]:
        if L["is_empty"]:
            continue
        u1 = abs(L["sig1"]) / max(s1a, 1e-9)
        if u1 > target:
            pen_strength += (u1 - target) * 5.0
        if u1 > 1.0:
            pen_strength += 100.0 + (u1 - 1.0) * 2000.0 + (u1 - 1.0)**2 * 5000.0

        u2 = abs(L["sig2"]) / max(s2a, 1e-9)
        if u2 > target:
            pen_strength += (u2 - target) * 5.0
        if u2 > 1.0:
            pen_strength += 100.0 + (u2 - 1.0) * 2000.0 + (u2 - 1.0)**2 * 5000.0

        u3 = abs(L["tau12"]) / max(t12a, 1e-9)
        if u3 > target:
            pen_strength += (u3 - target) * 5.0
        if u3 > 1.0:
            pen_strength += 100.0 + (u3 - 1.0) * 2000.0 + (u3 - 1.0)**2 * 5000.0

    pen_min = 0.0
    n_real_layers = sum(1 for L in res["layers"] if not L["is_empty"])
    if n_real_layers == 0:
        pen_min = 500.0 + (t_layer - res["delta_total_raw"])**2 * 1000
    elif res["delta_total"] < t_layer:
        pen_min = (t_layer - res["delta_total"])**2 * 1000

    return obj + pen_bounds + pen_strength + pen_half + pen_temp + pen_min + pen_balance + pen_quasi + pen_no_90


class LayupOptimizer:

    def __init__(self, method: str, params: dict, props: dict,
                 callback=None, stop_event=None):
        self.method = method; self.params = params; self.props = props
        self.cb = callback; self.stop = stop_event
        self.history_best = []; self.history_avg = []

    def _make_solver_class(self):

        props = self.props
        ndim = LAYUP_NDIM; lo = LAYUP_LO[:]; hi = LAYUP_HI[:]

        def F(x): return objective_layup(x, props)
        return F, ndim, lo, hi

    def run(self):
        F, ndim, lo, hi = self._make_solver_class()
        method = self.method; p = self.params

        if method == "HIPSO":
            return self._run_hipso(F, ndim, lo, hi, p)
        if method == "GA":
            return self._run_ga(F, ndim, lo, hi, p)
        if method == "PSO":
            return self._run_pso(F, ndim, lo, hi, p)
        return self._run_sa(F, ndim, lo, hi, p)

    def _run_hipso(self, F, n, lo, hi, p):
        nPop, M, z, f, cmax = p["nPop"], p["nGroups"], p["z"], p["f"], p["cmax"]
        a, b, c, pmut, max_iter = p["a"], p["b"], p["c"], p["pmut"], p["maxIter"]

        rand_x = lambda: [random.uniform(lo[d], hi[d]) for d in range(n)]
        rand_v = lambda: [(hi[d]-lo[d])*(random.random()*2-1)*0.10 for d in range(n)]
        clamp = lambda x: [max(lo[d], min(hi[d], x[d])) for d in range(n)]

        X = []; group_of = []
        if n == 7:
            n_fib = int(round(hi[5] - lo[5])) + 1
            n_mat = int(round(hi[6] - lo[6])) + 1

            all_pairs = [(f, m) for f in range(n_fib) for m in range(n_mat)]
            random.shuffle(all_pairs)
            group_targets = all_pairs[:M] if len(all_pairs) >= M else all_pairs
            for grp in range(M):
                fib_target, mat_target = group_targets[grp % len(group_targets)]
                for _ in range(nPop // M):
                    x = rand_x()
                    x[5] = max(lo[5], min(hi[5], fib_target + random.gauss(0, 0.25)))
                    x[6] = max(lo[6], min(hi[6], mat_target + random.gauss(0, 0.25)))
                    X.append(x); group_of.append(grp)
            while len(X) < nPop:
                X.append(rand_x()); group_of.append(len(X) % M)
        else:
            X = [rand_x() for _ in range(nPop)]
            group_of = [i % M for i in range(nPop)]

        V = [rand_v() for _ in range(nPop)]
        Pb = [x[:] for x in X]
        PbF = [F(x) for x in X]
        GbGX = [None]*M; GbGF = [float("inf")]*M; losses = [0]*M
        best_f = min(PbF); best_x = Pb[PbF.index(best_f)][:]
        for i, m in enumerate(group_of):
            if PbF[i] < GbGF[m]: GbGF[m] = PbF[i]; GbGX[m] = Pb[i][:]

        stagnation = 0; last_best = best_f
        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            for i in range(nPop):
                m = group_of[i]
                gbm = GbGX[m] if GbGX[m] else best_x
                for d in range(n):
                    u1, u2 = random.random(), random.random()
                    V[i][d] = (a*V[i][d] + b*u1*(Pb[i][d]-X[i][d])
                               + c*u2*(gbm[d]-X[i][d]))
                    vmax = (hi[d]-lo[d])*0.25
                    V[i][d] = max(-vmax, min(vmax, V[i][d]))
                    X[i][d] += V[i][d]
                    if X[i][d] < lo[d]: X[i][d] = lo[d]; V[i][d] = -V[i][d]/2
                    elif X[i][d] > hi[d]: X[i][d] = hi[d]; V[i][d] = -V[i][d]/2
                fi = F(X[i])
                if fi < PbF[i]: PbF[i] = fi; Pb[i] = X[i][:]
                if fi < best_f: best_f = fi; best_x = X[i][:]

            if it % z == 0:
                for mm in range(M):
                    mem = [i for i, g in enumerate(group_of) if g == mm]
                    if len(mem) < 2: continue
                    mem.sort(key=lambda i: PbF[i]); leader = mem[0]
                    span = [hi[d]-lo[d] for d in range(n)]
                    sigma_factor = max(0.05, math.sqrt(pmut/max(1-pmut,1e-3)*(len(mem)-1)))
                    for k in mem[1:]:
                        nd = math.sqrt(sum(((X[k][d]-X[leader][d])/span[d])**2
                                           for d in range(n)))/math.sqrt(n)
                        Rsup = math.sqrt(n)/(len(mem)*M*2*(1+it))
                        if nd < Rsup * 5:
                            X[k] = clamp([X[leader][d]+(random.random()*2-1)*span[d]*0.05*sigma_factor
                                          for d in range(n)])
                            V[k] = rand_v(); fk = F(X[k])
                            PbF[k] = fk; Pb[k] = X[k][:]
                            if fk < best_f: best_f = fk; best_x = X[k][:]

            if it < int(0.70*max_iter) and abs(best_f - last_best) < 1e-6:
                stagnation += 1
                if stagnation > 30:
                    order_idx = sorted(range(nPop), key=lambda i: -PbF[i])
                    for i in order_idx[:nPop//5]:
                        X[i] = rand_x(); V[i] = rand_v()
                        PbF[i] = F(X[i]); Pb[i] = X[i][:]
                    stagnation = 0
            else:
                stagnation = 0; last_best = best_f

            self.history_best.append(best_f)
            self.history_avg.append(sum(PbF)/len(PbF))
            if self.cb: self.cb(it, best_f, sum(PbF)/len(PbF), M, best_x[:])

        polish_iters = max(80, int(0.25 * max_iter))
        x_cur = best_x[:]; f_cur = best_f
        no_improve = 0
        for pit in range(polish_iters):
            if self.stop and self.stop.is_set(): break
            step_scale = 0.05 * math.exp(-3.5 * pit / polish_iters) + 0.0005
            x_try = []
            for d in range(n):
                step = (hi[d]-lo[d]) * step_scale
                x_try.append(max(lo[d], min(hi[d], x_cur[d] + random.gauss(0, step))))
            f_try = F(x_try)
            if f_try < f_cur:
                x_cur = x_try; f_cur = f_try
                no_improve = 0
                if f_cur < best_f:
                    best_f = f_cur; best_x = x_cur[:]
            else:
                no_improve += 1
                if no_improve > 20:
                    x_cur = best_x[:]; f_cur = best_f; no_improve = 0
            self.history_best.append(best_f)
            self.history_avg.append(f_cur)
            if self.cb: self.cb(max_iter+pit, best_f, f_cur, M, best_x[:])

        return best_x, best_f

    def _run_ga(self, F, n, lo, hi, p):
        nPop, max_iter = p["nPop"], p["maxIter"]
        pmut = p.get("pmut", 0.10); elite = max(2, nPop//20)
        rand_x = lambda: [random.uniform(lo[d], hi[d]) for d in range(n)]
        clamp = lambda x: [max(lo[d], min(hi[d], x[d])) for d in range(n)]
        pop = [rand_x() for _ in range(nPop)]
        fits = [F(x) for x in pop]
        best_f = min(fits); best_x = pop[fits.index(best_f)][:]
        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            order = sorted(range(nPop), key=lambda i: fits[i])
            new_pop = [pop[i][:] for i in order[:elite]]
            while len(new_pop) < nPop:
                cand = random.sample(range(nPop), 3)
                p1 = pop[min(cand, key=lambda i: fits[i])][:]
                cand = random.sample(range(nPop), 3)
                p2 = pop[min(cand, key=lambda i: fits[i])][:]
                alpha = random.random()
                child = [alpha*p1[d]+(1-alpha)*p2[d] for d in range(n)]
                for d in range(n):
                    if random.random() < pmut:
                        child[d] += random.gauss(0, (hi[d]-lo[d])*0.10)
                new_pop.append(clamp(child))
            pop = new_pop; fits = [F(x) for x in pop]
            cur = min(fits)
            if cur < best_f: best_f = cur; best_x = pop[fits.index(cur)][:]
            self.history_best.append(best_f)
            self.history_avg.append(sum(fits)/len(fits))
            if self.cb: self.cb(it, best_f, sum(fits)/len(fits), 1, best_x[:])
        return best_x, best_f

    def _run_pso(self, F, n, lo, hi, p):
        nPop, max_iter = p["nPop"], p["maxIter"]
        c1 = c2 = 1.5; w = 0.7
        X = [[random.uniform(lo[d], hi[d]) for d in range(n)] for _ in range(nPop)]
        V = [[(hi[d]-lo[d])*(random.random()*2-1)*0.1 for d in range(n)] for _ in range(nPop)]
        Pb = [x[:] for x in X]; PbF = [F(x) for x in X]
        best_f = min(PbF); best_x = Pb[PbF.index(best_f)][:]
        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            for i in range(nPop):
                for d in range(n):
                    r1, r2 = random.random(), random.random()
                    V[i][d] = w*V[i][d]+c1*r1*(Pb[i][d]-X[i][d])+c2*r2*(best_x[d]-X[i][d])
                    X[i][d] += V[i][d]
                    if X[i][d] < lo[d]: X[i][d] = lo[d]; V[i][d] = -V[i][d]/2
                    elif X[i][d] > hi[d]: X[i][d] = hi[d]; V[i][d] = -V[i][d]/2
                fi = F(X[i])
                if fi < PbF[i]: PbF[i] = fi; Pb[i] = X[i][:]
                if fi < best_f: best_f = fi; best_x = X[i][:]
            self.history_best.append(best_f)
            self.history_avg.append(sum(PbF)/len(PbF))
            if self.cb: self.cb(it, best_f, sum(PbF)/len(PbF), 1, best_x[:])
        return best_x, best_f

    def _run_sa(self, F, n, lo, hi, p):
        max_iter = p["maxIter"]; T0 = 1500.0; alpha = 0.995
        x = [random.uniform(lo[d], hi[d]) for d in range(n)]
        f = F(x); best_x, best_f = x[:], f; T = T0
        for it in range(max_iter):
            if self.stop and self.stop.is_set(): break
            x_new = []
            for d in range(n):
                step = (hi[d]-lo[d])*0.1*(T/T0)
                x_new.append(max(lo[d], min(hi[d], x[d] + random.gauss(0, step))))
            f_new = F(x_new); df = f_new - f
            if df < 0 or random.random() < math.exp(-df/max(T, 1e-9)):
                x = x_new; f = f_new
                if f < best_f: best_f = f; best_x = x[:]
            T *= alpha
            self.history_best.append(best_f)
            self.history_avg.append(f)
            if self.cb: self.cb(it, best_f, f, 1, best_x[:])
        return best_x, best_f

LAYUP_DEFAULTS = {
    "Nx":       1800.0,   # Н/мм — погонне зусилля по х
    "Ny":        900.0,   # Н/мм — по y
    "qxy":        50.0,   # Н/мм — зсувне погонне
    "k_safety":    1.5,   # коефіцієнт запасу міцності (>=1.0)
    "T_max":      80.0,   # C  — макс. температура середовища
    # НОВЕ: розмір плити (для обчислення маси та вартості реального виробу)
    "plate_L":  1000.0,   # мм — довжина плити
    "plate_W":  1000.0,   # мм — ширина плити
    # Фіксований технологічний параметр (не змінюється користувачем)
    "t_layer":   0.125,   # мм — стандартна товщина одного пле (prepreg)
}

CLR = {
    "bg":"#f0f0f0", "title_bg":"#1e3a6e", "title_fg":"#ffffff",
    "header_bg":"#dce4f0", "header_fg":"#1e3a6e",
    "row_even":"#f5f8ff", "row_odd":"#ffffff",
    "entry_bg":"#fafcff", "btn_bg":"#e8e8e8",
    "btn_act":"#1e3a6e", "btn_act_fg":"#ffffff",
    "result_fg":"#1a6030", "accent":"#1e3a6e",
    "info_bg":"#eef2fb", "best":"#16a34a",
    "warn":"#dc2626", "group_bg":"#e8edf5",
}
F_LBL=("Segoe UI",10); F_BLD=("Segoe UI",10,"bold")
F_MONO=("Consolas",10); F_MNB=("Consolas",11,"bold")
F_TTL=("Segoe UI",11,"bold"); F_HDR=("Segoe UI",9,"bold")
F_SML=("Segoe UI",9); F_SMB=("Segoe UI",9,"bold")


def make_titlebar(parent, text):
    fr = tk.Frame(parent, bg=CLR["title_bg"]); fr.pack(fill="x")
    tk.Label(fr, text=f"■  {text}", bg=CLR["title_bg"], fg=CLR["title_fg"],
             font=F_TTL, anchor="w", padx=10, pady=5).pack(side="left")
    return fr

def styled_btn(parent, text, command, primary=False, danger=False, width=18):
    if danger: bg, fg = "#dc2626", "#fff"
    elif primary: bg, fg = CLR["btn_act"], CLR["btn_act_fg"]
    else: bg, fg = CLR["btn_bg"], "#222"
    return tk.Button(parent, text=text, command=command, bg=bg, fg=fg,
                     font=F_LBL, relief="raised", bd=2, cursor="hand2",
                     width=width, activebackground="#2e5baa", activeforeground="#fff")


class WindowInitialData(tk.Toplevel):
    def __init__(self, master, app):
        super().__init__(master); self.app = app
        self.title("Початкові дані")
        self.resizable(True, True); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        self.geometry("880x720")
        self._build()

    def _build(self):
        make_titlebar(self, "Початкові дані")

        bot = tk.Frame(self, bg=CLR["bg"], padx=12, pady=8)
        bot.pack(side="bottom", fill="x")
        self.chk_opt = tk.BooleanVar(value=True)
        tk.Checkbutton(bot, text="Оптимізувати", variable=self.chk_opt,
                       bg=CLR["bg"], font=F_BLD, fg=CLR["accent"]).pack(side="left")
        styled_btn(bot, "Розрахувати", self._on_calc, primary=True, width=16).pack(side="right", padx=4)
        styled_btn(bot, "Первинний", self._on_primary, width=12).pack(side="right", padx=4)
        styled_btn(bot, "Скинути", self._on_reset, width=10).pack(side="right", padx=4)

        scroll_outer = tk.Frame(self, bg=CLR["bg"])
        scroll_outer.pack(fill="both", expand=True)
        canvas = tk.Canvas(scroll_outer, bg=CLR["bg"], highlightthickness=0)
        vbar = ttk.Scrollbar(scroll_outer, orient="vertical", command=canvas.yview)
        canvas.configure(yscrollcommand=vbar.set)
        vbar.pack(side="right", fill="y")
        canvas.pack(side="left", fill="both", expand=True)
        inner = tk.Frame(canvas, bg=CLR["bg"])
        inner_id = canvas.create_window((0, 0), window=inner, anchor="nw")
        def _on_inner_cfg(e):
            canvas.configure(scrollregion=canvas.bbox("all"))
            canvas.itemconfig(inner_id, width=canvas.winfo_width())
        inner.bind("<Configure>", _on_inner_cfg)
        canvas.bind("<Configure>",
                    lambda e: canvas.itemconfig(inner_id, width=e.width))
        def _on_wheel(e):
            canvas.yview_scroll(int(-1*(e.delta/120)), "units")
        canvas.bind_all("<MouseWheel>", _on_wheel)
        self.protocol("WM_DELETE_WINDOW",
                      lambda: (canvas.unbind_all("<MouseWheel>"), self.withdraw()))

        info = tk.Frame(inner, bg=CLR["info_bg"], padx=10, pady=6); info.pack(fill="x")
        tk.Label(info, font=F_SML, bg=CLR["info_bg"], fg="#444",
                 wraplength=820, justify="left", text=(
            "ℹ Чекбокс «Оптимізувати»:  ☑ — кнопка «Розрахувати» запускає "
            "оптимізацію складу за обраним методом;  ☐ — лише первинний "
            "розрахунок балансів для введеного користувачем складу."
        )).pack(anchor="w")

        tech_fr = tk.Frame(inner, bg=CLR["group_bg"], padx=10, pady=8); tech_fr.pack(fill="x")
        tk.Label(tech_fr, text="Технологічні режими переробки:",
                 bg=CLR["group_bg"], font=F_SMB, fg=CLR["accent"]).grid(row=0, column=0, columnspan=6, sticky="w")
        self.tech_vars = {}
        for i, (key, name, lo, hi, unit) in enumerate([
            ("T_pol", "T полімеризації", 80, 180, "°C"),
            ("P_con", "Тиск консолідації", 0.5, 1.5, "МПа"),
            ("tau_h", "Час витримки", 1, 8, "год"),
        ]):
            tk.Label(tech_fr, text=f"{name} ({unit}):", bg=CLR["group_bg"], font=F_SML).grid(
                row=1, column=i*2, padx=4, pady=4, sticky="e")
            v = tk.DoubleVar(value=TECH_DEFAULTS[key])
            self.tech_vars[key] = v
            tk.Entry(tech_fr, textvariable=v, width=8, font=F_MONO, justify="center",
                     bg=CLR["entry_bg"], relief="sunken", bd=1).grid(
                row=1, column=i*2+1, padx=4, pady=4)

        tbl_fr = tk.Frame(inner, bg=CLR["bg"], padx=12, pady=6); tbl_fr.pack(fill="x")
        for col, (h, w) in enumerate(zip(
                ["Значення", "Обмеження (кг/т)", "Складова рецептури", "Ціна (грн/кг)"],
                [10, 16, 32, 12])):
            tk.Label(tbl_fr, text=h, bg=CLR["header_bg"], fg=CLR["header_fg"],
                     font=F_HDR, width=w, relief="groove", bd=1, padx=4, pady=3).grid(
                row=0, column=col, padx=1, pady=1, sticky="nsew")

        self.val_vars, self.price_vars = [], []
        cur_group = None; row = 1
        for c in COMPONENTS:
            if c["group"] != cur_group:
                tk.Label(tbl_fr, text=f"  ▸ {c['group']}", bg=CLR["group_bg"], fg=CLR["accent"],
                         font=F_SMB, anchor="w", padx=4).grid(
                    row=row, column=0, columnspan=4, sticky="ew", pady=(4,1))
                row += 1; cur_group = c["group"]
            bg = CLR["row_even"] if row % 2 == 0 else CLR["row_odd"]
            v = tk.DoubleVar(value=round((c["lo"]+c["hi"])/2, 1))
            self.val_vars.append(v)
            tk.Entry(tbl_fr, textvariable=v, width=10, font=F_MONO, justify="center",
                     bg=CLR["entry_bg"], relief="sunken", bd=1).grid(
                row=row, column=0, padx=1, pady=1, ipady=2)
            tk.Label(tbl_fr, text=f"{c['lo']}–{c['hi']}", bg=bg, font=F_SML,
                     width=16, anchor="center").grid(row=row, column=1, padx=1, pady=1, sticky="nsew")
            tk.Label(tbl_fr, text=c["name"], bg=bg, font=F_LBL, width=32,
                     anchor="w", padx=4).grid(row=row, column=2, padx=1, pady=1, sticky="nsew")
            p = tk.DoubleVar(value=c["price"]); self.price_vars.append(p)
            tk.Entry(tbl_fr, textvariable=p, width=8, font=F_MONO, justify="center",
                     bg=CLR["entry_bg"], relief="sunken", bd=1).grid(
                row=row, column=3, padx=1, pady=1, ipady=2)
            row += 1

        layup_fr = tk.LabelFrame(inner, text="Прайс для модуля «Схема армування»",
                                 bg=CLR["bg"], font=F_SMB, fg=CLR["accent"],
                                 padx=8, pady=4)
        layup_fr.pack(fill="x", padx=12, pady=(8,8))

        cols_fr = tk.Frame(layup_fr, bg=CLR["bg"]); cols_fr.pack(fill="x")
        fiber_col = tk.LabelFrame(cols_fr, text=f"Волокна ({len(FIBERS)} типів)",
                                  bg=CLR["bg"], font=F_SML, fg=CLR["accent"])
        fiber_col.pack(side="left", fill="both", expand=True, padx=(0,6))
        self.fiber_price_vars = []
        for i, f in enumerate(FIBERS):
            r = tk.Frame(fiber_col, bg=CLR["bg"]); r.pack(fill="x", pady=1)
            tk.Label(r, text=f["name"], bg=CLR["bg"], font=F_SML,
                     width=22, anchor="w").pack(side="left", padx=4)
            v = tk.DoubleVar(value=f["price"]); self.fiber_price_vars.append(v)
            tk.Label(r, text="грн/кг", bg=CLR["bg"], font=F_SML,
                     fg="#666").pack(side="right")
            tk.Entry(r, textvariable=v, width=8, font=F_MONO, justify="center",
                     bg=CLR["entry_bg"], relief="sunken", bd=1).pack(side="right", padx=4)

        matrix_col = tk.LabelFrame(cols_fr, text=f"Матриці ({len(MATRICES)} типів)",
                                   bg=CLR["bg"], font=F_SML, fg=CLR["accent"])
        matrix_col.pack(side="left", fill="both", expand=True, padx=(6,0))
        self.matrix_price_vars = []
        for i, m in enumerate(MATRICES):
            r = tk.Frame(matrix_col, bg=CLR["bg"]); r.pack(fill="x", pady=1)
            tk.Label(r, text=m["name"], bg=CLR["bg"], font=F_SML,
                     width=22, anchor="w").pack(side="left", padx=4)
            v = tk.DoubleVar(value=m["price"]); self.matrix_price_vars.append(v)
            tk.Label(r, text="грн/кг", bg=CLR["bg"], font=F_SML,
                     fg="#666").pack(side="right")
            tk.Entry(r, textvariable=v, width=8, font=F_MONO, justify="center",
                     bg=CLR["entry_bg"], relief="sunken", bd=1).pack(side="right", padx=4)

        apply_fr = tk.Frame(layup_fr, bg=CLR["bg"]); apply_fr.pack(fill="x", pady=(4,0))
        tk.Label(apply_fr, bg=CLR["bg"], font=F_SML, fg="#666",
                 text="ℹ Натисніть «Застосувати ціни» перед запуском модуля армування"
                 ).pack(side="left")
        styled_btn(apply_fr, "Застосувати ціни", self._apply_layup_prices,
                   width=20).pack(side="right", padx=4)

    def get_x(self): return [v.get() for v in self.val_vars]
    def get_prices(self): return [v.get() for v in self.price_vars]
    def get_tech(self): return {k: v.get() for k, v in self.tech_vars.items()}

    def _on_reset(self):
        for v, c in zip(self.val_vars, COMPONENTS):
            v.set(round((c["lo"]+c["hi"])/2, 1))
        for v, c in zip(self.price_vars, COMPONENTS): v.set(c["price"])
        for k, v in self.tech_vars.items(): v.set(TECH_DEFAULTS[k])
        for v, f in zip(self.fiber_price_vars, FIBERS): v.set(f["price"])
        for v, m in zip(self.matrix_price_vars, MATRICES): v.set(m["price"])

    def _apply_layup_prices(self):
        try:
            for v, f in zip(self.fiber_price_vars, FIBERS):
                f["price"] = max(0.0, float(v.get()))
            for v, m in zip(self.matrix_price_vars, MATRICES):
                m["price"] = max(0.0, float(v.get()))
            messagebox.showinfo("Прайс оновлено",
                f"Збережено: {len(FIBERS)} цін на волокна, "
                f"{len(MATRICES)} цін на матриці.\n"
                "Тепер запустіть модуль «Схема армування волокон».")
        except (tk.TclError, ValueError) as e:
            messagebox.showerror("Помилка", f"Некоректне значення ціни: {e}")

    def _on_primary(self): self.app.show_primary(self.get_x(), self.get_prices(), self.get_tech())

    def _on_calc(self):
        if self.chk_opt.get(): self.app.start_optimization()
        else: self.app.show_primary(self.get_x(), self.get_prices(), self.get_tech())

class WindowPrimary(tk.Toplevel):
    def __init__(self, master):
        super().__init__(master); self.title("Первинний розрахунок")
        self.resizable(False, False); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        make_titlebar(self, "Первинний розрахунок")
        self.frm = tk.Frame(self, bg=CLR["bg"], padx=16, pady=10); self.frm.pack(fill="both", expand=True)
        self.labels = {}
        items = [
            ("total","Сукупна маса рецептурної суміші"),
            ("cost", "Вартість рецептури"),
            ("vf",   "Об'ємний вміст волокна Vf"),
            ("conv", "Прогноз ступеня конверсії"),
            ("mat_bal","Порушення матеріального балансу"),
            ("heat_bal","Порушення теплового балансу полімеризації"),
        ]
        for i, (k, lbl) in enumerate(items):
            bg = CLR["row_even"] if i % 2 == 0 else CLR["row_odd"]
            fr = tk.Frame(self.frm, bg=bg, pady=8, padx=4); fr.pack(fill="x", pady=2)
            v = tk.Label(fr, text="—", bg=bg, font=F_MNB, fg=CLR["accent"],
                         width=20, anchor="e")
            v.pack(side="left", padx=(0,20))
            tk.Label(fr, text=lbl, bg=bg, font=F_LBL, anchor="w").pack(side="left")
            self.labels[k] = v
        bot = tk.Frame(self, bg=CLR["bg"], pady=8, padx=12); bot.pack(fill="x")
        styled_btn(bot, "Закрити", self.withdraw, width=12).pack(side="right")
        self.withdraw()

    def update_data(self, x, prices, tech):
        total = sum(x); cost = sum(x[i]*prices[i] for i in range(NDIM))
        p = compute_properties(x, tech)
        sm = "+" if p["mat_bal"]>0 else ""; sh = "+" if p["heat_bal"]>0 else ""
        self.labels["total"].config(text=f"{total:.1f} кг/т")
        self.labels["cost"].config(text=f"{cost:.0f} грн/т")
        self.labels["vf"].config(text=f"{p['vf']*100:.1f} %")
        self.labels["conv"].config(text=f"{p['conv']:.1f} %")
        self.labels["mat_bal"].config(text=f"{sm}{p['mat_bal']:.3f} кг/т")
        self.labels["heat_bal"].config(text=f"{sh}{p['heat_bal']:.1f} кДж/кг")
        self.deiconify(); self.lift()

class WindowParams(tk.Toplevel):
    METHODS = ["HIPSO", "GA", "PSO", "SA"]

    def __init__(self, master, app):
        super().__init__(master); self.app = app
        self.title("Параметри методу оптимізації")
        self.resizable(False, False); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        self._build()

    def _build(self):
        make_titlebar(self, "Параметри методу оптимізації")
        sel = tk.Frame(self, bg=CLR["bg"], padx=14, pady=8); sel.pack(fill="x")
        tk.Label(sel, text="Метод:", bg=CLR["bg"], font=F_BLD).pack(side="left")
        self.method = tk.StringVar(value="HIPSO")
        ttk.Combobox(sel, textvariable=self.method, values=self.METHODS,
                     state="readonly", width=14, font=F_LBL).pack(side="left", padx=8)
        self.method.trace_add("write", lambda *a: self._render_params())
        styled_btn(sel, " Порівняти всі методи", self.app.start_comparison,
                   width=24).pack(side="right", padx=4)

        self.params_frame = tk.Frame(self, bg=CLR["bg"], padx=14, pady=4)
        self.params_frame.pack(fill="both")

        bot = tk.Frame(self, bg=CLR["bg"], padx=14, pady=8); bot.pack(fill="x")
        styled_btn(bot, "Скинути за замовчуванням", self._reset, width=24).pack(side="left")
        styled_btn(bot, " Розрахувати", self.app.start_optimization,
                   primary=True, width=16).pack(side="right")

        self._render_params()

    def _render_params(self):
        for w in self.params_frame.winfo_children(): w.destroy()
        self.var_vars = {}
        method = self.method.get()

        defaults = {
            "HIPSO": [
                ("nPop",    "Кількість пошукових агентів",        80),
                ("nGroups", "Кількість груп агентів (поч.)",       5),    #
                ("z",       "Період внутрішньогрупового стиснення",11),
                ("f",       "Період міжгрупового стиснення",       13),
                ("cmax",    "Максимум програшів групи",             5),
                ("a",       "Інерція a",                          0.77),
                ("b",       "Ностальгія b ≈ 2·a",                  1.53),
                ("c",       "Ройова мораль c ≈ 2·a",                1.64),
                ("pmut",    "Імовірність мутації",                 0.95),
                ("maxIter", "Максимум ітерацій",                   500),
            ],
            "GA": [
                ("nPop",    "Розмір популяції",     120),
                ("pmut",    "Імовірність мутації",  0.10),
                ("maxIter", "Кількість поколінь",   500),
            ],
            "PSO": [
                ("nPop",    "Кількість часток рою", 120),
                ("maxIter", "Кількість ітерацій",   500),
            ],
            "SA": [
                ("maxIter", "Кількість ітерацій",  5000),
            ],
        }
        for idx, (key, lbl, val) in enumerate(defaults[method]):
            row, col = idx // 2, (idx % 2) * 3
            v = tk.DoubleVar(value=val); self.var_vars[key] = v
            tk.Label(self.params_frame, text=str(val), bg=CLR["bg"],
                     font=F_MNB, fg=CLR["accent"], width=7, anchor="e").grid(
                row=row, column=col, padx=(8,4), pady=4, sticky="e")
            tk.Entry(self.params_frame, textvariable=v, width=8, font=F_MONO,
                     justify="center", bg=CLR["entry_bg"], relief="sunken", bd=1).grid(
                row=row, column=col+1, padx=4, pady=4)
            tk.Label(self.params_frame, text=lbl, bg=CLR["bg"], font=F_LBL,
                     anchor="w", width=34).grid(
                row=row, column=col+2, padx=(2,16), pady=4, sticky="w")

    def get_method(self): return self.method.get()

    def get_params(self):
        p = {k: v.get() for k, v in self.var_vars.items()}
        for k in ("nPop","nGroups","z","f","cmax","maxIter"):
            if k in p: p[k] = int(p[k])
        return p

    def _reset(self): self._render_params()

class WindowWork(tk.Toplevel):
    def __init__(self, master):
        super().__init__(master); self.title("Робота алгоритму")
        self.resizable(False, False); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        make_titlebar(self, "Робота алгоритму")
        frm = tk.Frame(self, bg=CLR["bg"], padx=20, pady=10); frm.pack(fill="both", expand=True)
        self.lbls = {}
        for k, lbl in [("method","Метод"),("iter","Generation / Iteration"),
                       ("best","Best Fitness"),("avg","Average Fitness"),
                       ("group","Кількість груп (HIPSO)"),("time","Time")]:
            fr = tk.Frame(frm, bg=CLR["row_even"], pady=10, padx=4); fr.pack(fill="x", pady=1)
            v = tk.Label(fr, text="—", bg=CLR["row_even"], font=F_MNB,
                         fg=CLR["accent"], width=22, anchor="e")
            v.pack(side="left", padx=(0,24))
            tk.Label(fr, text=lbl, bg=CLR["row_even"], font=F_LBL,
                     anchor="w", width=22).pack(side="left")
            self.lbls[k] = v
        bot = tk.Frame(self, bg=CLR["bg"], pady=6, padx=14); bot.pack(fill="x")
        styled_btn(bot, "Закрити", self.withdraw, width=12).pack(side="right")
        self.withdraw()

    def update_data(self, method, it, best, avg, ngroups, elapsed):
        self.lbls["method"].config(text=method)
        self.lbls["iter"].config(text=str(it))
        self.lbls["best"].config(text=f"{best:.5f}")
        self.lbls["avg"].config(text=f"{avg:.5f}")
        self.lbls["group"].config(text=str(ngroups))
        self.lbls["time"].config(text=f"{elapsed:.3f} s")

    def show(self): self.deiconify(); self.lift()

class WindowResult(tk.Toplevel):
    def __init__(self, master):
        super().__init__(master); self.title("Результат оптимізації")
        self.resizable(False, False); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        make_titlebar(self, "Результат оптимізації")

        main = tk.Frame(self, bg=CLR["bg"], padx=10, pady=8); main.pack(fill="both", expand=True)

        left = tk.LabelFrame(main, text="Оптимальний склад рецептури",
                             bg=CLR["bg"], font=F_SMB, fg=CLR["accent"])
        left.pack(side="left", fill="both", expand=True, padx=(0,4))
        self.comp_lbls = []
        cur_group = None; row = 0
        for c in COMPONENTS:
            if c["group"] != cur_group:
                tk.Label(left, text=f"▸ {c['group']}", bg=CLR["group_bg"],
                         fg=CLR["accent"], font=F_SMB, anchor="w").grid(
                    row=row, column=0, columnspan=2, sticky="ew", pady=(2,0), padx=2)
                row += 1; cur_group = c["group"]
            tk.Label(left, text=c["name"], bg=CLR["row_even"] if row%2==0 else CLR["row_odd"],
                     font=F_SML, anchor="w").grid(row=row, column=0, sticky="ew", padx=2, pady=1)
            v = tk.Label(left, text="—", font=F_MNB, fg=CLR["accent"],
                         width=14, anchor="e", bg=CLR["row_even"] if row%2==0 else CLR["row_odd"])
            v.grid(row=row, column=1, sticky="ew", padx=2, pady=1)
            self.comp_lbls.append(v); row += 1
        left.columnconfigure(0, weight=1)

        right = tk.LabelFrame(main, text="Властивості та показники ПКМ",
                              bg=CLR["bg"], font=F_SMB, fg=CLR["accent"])
        right.pack(side="left", fill="both", expand=True, padx=(4,0))
        self.right_lbls = {}
        rows_def = [
            ("fitness",  "Фітнес-функція",                      CLR["best"]),
            ("cost",     "Собівартість, грн/т",                 CLR["accent"]),
            ("sigma_t",  "σ при розтягуванні, МПа",             "#222"),
            ("sigma_c",  "σ при стисканні, МПа",                "#222"),
            ("tau",      "Зсувна міцність τ, МПа",              "#222"),
            ("E_mod",    "Модуль пружності E, ГПа",             "#222"),
            ("por",      "Пористість, %",                        "#222"),
            ("conv",     "Ступінь конверсії, %",                 "#222"),
            ("density",  "Густина, г/см³",                       "#222"),
            ("Tg",       "Tg (склування), °C",                   "#222"),
            ("vf",       "Об. вміст волокна Vf, %",              CLR["result_fg"]),
            ("mat_bal",  "Корекція мат. балансу, кг/т",         "#444"),
            ("heat_bal", "Корекція тепл. балансу, кДж/кг",      "#444"),
        ]
        for r, (key, lbl, fg) in enumerate(rows_def):
            tk.Label(right, text=lbl, bg=CLR["row_even"] if r%2==0 else CLR["row_odd"],
                     font=F_SML, anchor="w").grid(row=r, column=0, sticky="ew", padx=2, pady=1)
            v = tk.Label(right, text="—", font=F_MNB, fg=fg, width=15, anchor="e",
                         bg=CLR["row_even"] if r%2==0 else CLR["row_odd"])
            v.grid(row=r, column=1, sticky="ew", padx=2, pady=1)
            self.right_lbls[key] = v
        right.columnconfigure(0, weight=1)

        self.info = tk.Label(self, text="", bg=CLR["info_bg"], font=F_SML,
                             fg="#333", anchor="w", padx=12, pady=6)
        self.info.pack(fill="x", padx=10, pady=(0,4))
        bot = tk.Frame(self, bg=CLR["bg"], pady=6, padx=12); bot.pack(fill="x")
        styled_btn(bot, "Закрити", self.withdraw, width=12).pack(side="right")
        self.withdraw()

    def update_data(self, method, x, f, prices, tech, niters, elapsed):
        p = compute_properties(x, tech); cost = sum(x[i]*prices[i] for i in range(NDIM))
        for i, lbl in enumerate(self.comp_lbls): lbl.config(text=f"{x[i]:.2f} кг/т")
        sm = "+" if p["mat_bal"]>0 else ""; sh = "+" if p["heat_bal"]>0 else ""
        self.right_lbls["fitness"].config(text=f"{f:.5f}")
        self.right_lbls["cost"].config(text=f"{cost:.0f}")
        self.right_lbls["sigma_t"].config(text=f"{p['sigma_t']:.1f}")
        self.right_lbls["sigma_c"].config(text=f"{p['sigma_c']:.1f}")
        self.right_lbls["tau"].config(text=f"{p['tau']:.1f}")
        self.right_lbls["E_mod"].config(text=f"{p['E_mod']:.1f}")
        self.right_lbls["por"].config(text=f"{p['por']:.2f}")
        self.right_lbls["conv"].config(text=f"{p['conv']:.1f}")
        self.right_lbls["density"].config(text=f"{p['density']:.3f}")
        self.right_lbls["Tg"].config(text=f"{p['Tg']:.1f}")
        self.right_lbls["vf"].config(text=f"{p['vf']*100:.1f}")
        self.right_lbls["mat_bal"].config(text=f"{sm}{p['mat_bal']:.3f}")
        self.right_lbls["heat_bal"].config(text=f"{sh}{p['heat_bal']:.1f}")
        self.info.config(text=(
            f"  Метод: {method}   │   Ітерацій: {niters}   │   Час: {elapsed:.2f} с"
            f"   │   Vf={p['vf']*100:.1f}% (carb={p['vf_carb']*100:.0f}%, "
            f"glass={p['vf_glass']*100:.0f}%, aram={p['vf_aram']*100:.0f}%)"))
        self.deiconify(); self.lift()

class WindowConvergence(tk.Toplevel):
    def __init__(self, master):
        super().__init__(master); self.title("Збіжність оптимізації")
        self.resizable(True, True); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        make_titlebar(self, "Збіжність оптимізації")
        if HAS_MPL:
            self.fig = Figure(figsize=(8, 4.5), dpi=96, facecolor="#f5f8ff")
            self.ax  = self.fig.add_subplot(111); self._style_ax()
            self.canvas = FigureCanvasTkAgg(self.fig, master=self)
            self.canvas.get_tk_widget().pack(fill="both", expand=True, padx=12, pady=8)
        else:
            tk.Label(self, text="Встановіть matplotlib для графіку",
                     bg=CLR["bg"], font=F_LBL, fg="#888").pack(pady=30)
        bot = tk.Frame(self, bg=CLR["bg"], pady=6, padx=12); bot.pack(fill="x")
        styled_btn(bot, "Закрити", self.withdraw, width=12).pack(side="right")
        self.withdraw()

    def _style_ax(self):
        self.ax.set_facecolor("#fafcff")
        self.ax.set_xlabel("Ітерація", fontsize=9)
        self.ax.set_ylabel("Фітнес-функція", fontsize=9)
        self.ax.set_title("Збіжність методів оптимізації", fontsize=10, color=CLR["accent"])
        self.ax.tick_params(labelsize=8)
        self.ax.grid(True, color="#dde3ee", linewidth=0.7)
        self.fig.tight_layout()

    def update_single(self, method, best, avg):
        if not HAS_MPL: return
        self.ax.cla(); self._style_ax()
        x = list(range(len(best)))
        self.ax.plot(x, best, color="#1e3a6e", linewidth=2, label=f"{method} — Best")
        self.ax.plot(x, avg,  color="#f59e0b", linewidth=1.5, linestyle="--",
                     alpha=0.75, label=f"{method} — Average")
        self.ax.legend(fontsize=8); self.fig.tight_layout(); self.canvas.draw_idle()
        self.deiconify(); self.lift()

    def update_compare(self, results):
        if not HAS_MPL: return
        self.ax.cla(); self._style_ax()
        colors = {"HIPSO":"#1e3a6e","GA":"#dc2626","PSO":"#16a34a","SA":"#7c3aed"}
        for m, hist in results.items():
            if not hist: continue
            x = list(range(len(hist)))
            self.ax.plot(x, hist, color=colors.get(m,"#888"), linewidth=2, label=m)
        self.ax.legend(fontsize=10, loc="upper right")
        self.ax.set_title("Порівняння збіжності методів", fontsize=10, color=CLR["accent"])
        self.fig.tight_layout(); self.canvas.draw_idle()
        self.deiconify(); self.lift()

class WindowComparison(tk.Toplevel):
    def __init__(self, master):
        super().__init__(master); self.title("Порівняння методів")
        self.resizable(True, True); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        make_titlebar(self, "Порівняльна таблиця методів оптимізації")
        outer = tk.Frame(self, bg=CLR["bg"]); outer.pack(fill="both", expand=True, padx=12, pady=8)
        self.lbl_status = tk.Label(outer, text="", bg=CLR["bg"], font=F_BLD, fg=CLR["accent"])
        self.lbl_status.pack(anchor="w", pady=(0,8))
        self.tbl_frame = tk.Frame(outer, bg=CLR["bg"]); self.tbl_frame.pack(fill="both", expand=True)
        self.note = tk.Label(outer, text="", bg=CLR["info_bg"], font=F_SML,
                             fg="#333", padx=12, pady=8, anchor="w", justify="left")
        self.note.pack(fill="x", pady=(8,0))
        bot = tk.Frame(self, bg=CLR["bg"], pady=6, padx=12); bot.pack(fill="x")
        styled_btn(bot, "Закрити", self.withdraw, width=12).pack(side="right")
        self.withdraw()

    def update_data(self, results):

        for w in self.tbl_frame.winfo_children(): w.destroy()
        global_best = min(r["best"] for r in results.values())
        max_sigma = max((statistics.stdev(r["fits"]) if len(r["fits"])>1 else 0)
                        for r in results.values()) or 1.0

        scored = {}
        for m, r in results.items():
            mean_f  = statistics.mean(r["fits"])
            stdev_f = statistics.stdev(r["fits"]) if len(r["fits"]) > 1 else 0.0
            threshold = global_best * 1.005
            success = 100 * sum(1 for f in r["fits"] if f <= threshold) / len(r["fits"])
            f_best_norm = r["best"] / global_best
            sigma_norm  = stdev_f / max_sigma
            score = 0.40*f_best_norm + 0.40*(1 - success/100) + 0.20*sigma_norm
            eps_pct = (mean_f - global_best) / global_best * 100.0
            scored[m] = {
                "mean":mean_f, "stdev":stdev_f, "success":success,
                "f_best_norm":f_best_norm, "score":score, "best":r["best"],
                "time":r["time"], "eps_pct":eps_pct,
            }

        ordered = sorted(scored.items(), key=lambda kv: kv[1]["score"])
        winner = ordered[0][0]

        hdr = ["Метод","M{F}","σ{F}","P, %","F_best","ε, %","Score","Час, с"]
        widths = [8,12,12,8,9,8,9,9]
        for c, (h, w) in enumerate(zip(hdr, widths)):
            tk.Label(self.tbl_frame, text=h, bg=CLR["header_bg"], fg=CLR["header_fg"],
                     font=F_HDR, width=w, relief="groove", bd=1, padx=4, pady=4).grid(
                row=0, column=c, padx=1, pady=1, sticky="nsew")
        for row_idx, (method, s) in enumerate(ordered, start=1):
            bg = CLR["row_even"] if row_idx % 2 == 0 else CLR["row_odd"]
            highlight = method == winner
            fg_method = CLR["best"] if highlight else "#222"
            eps_color = (CLR["best"] if s["eps_pct"] < 0.5 else
                         ("#d97706" if s["eps_pct"] < 5.0 else CLR["warn"]))
            cells = [
                (f"{'★ ' if highlight else '  '}{method}", F_BLD, fg_method),
                (f"{s['mean']:.4f}",  F_MONO, "#222"),
                (f"{s['stdev']:.4f}", F_MONO, "#222"),
                (f"{s['success']:.1f}", F_MNB if highlight else F_MONO,
                 CLR["best"] if s['success']>=80 else
                 (CLR["warn"] if s['success']<40 else "#222")),
                (f"{s['f_best_norm']:.4f}", F_MNB if highlight else F_MONO, fg_method),
                (f"{s['eps_pct']:.3f}", F_MONO, eps_color),
                (f"{s['score']:.4f}",
                 F_MNB if highlight else F_MONO,
                 CLR["best"] if highlight else "#222"),
                (f"{s['time']:.2f}", F_MONO, "#444"),
            ]
            for c, (txt, font, fg) in enumerate(cells):
                tk.Label(self.tbl_frame, text=txt, bg=bg, font=font, fg=fg,
                         width=widths[c], anchor="center", relief="ridge",
                         bd=1, padx=4, pady=5).grid(
                    row=row_idx, column=c, padx=1, pady=1, sticky="nsew")

        self.lbl_status.config(
            text=(f"✔ Переможець: {winner}     "
                  f"(Score = {scored[winner]['score']:.4f},  "
                  f"P = {scored[winner]['success']:.1f}%,  "
                  f"F_best = {scored[winner]['f_best_norm']:.4f},  "
                  f"ε = {scored[winner]['eps_pct']:.3f}%)"))

        self.note.config(text=(
            " КОМПОЗИТНИЙ РЕЙТИНГ :\n"
            "    Score = 0.40·F_best_norm + 0.40·(1 − P/100) + 0.20·σ_norm   (менший = кращий)\n\n"
            "    M{F}   — середнє значення фітнесу по N запусках\n"
            "    σ{F}   — середньоквадратичне відхилення (стабільність)\n"
            "    P, %   — імовірність успіху: частка запусків з f ≤ 1.005·F_global (надійність)\n"
            "    F_best — нормоване найкраще знайдене значення (1.000 = глобальний оптимум)\n"
            "    ε, %   — відносна похибка середнього: ε = (M{F} − F_global)/F_global × 100%"
        ))
        self.deiconify(); self.lift()


class WindowFiberLayup(tk.Toplevel):

    def __init__(self, master, app):
        super().__init__(master); self.app = app
        self.title("Оптимальна схема армування волокон")
        self.resizable(False, False); self.configure(bg=CLR["bg"])
        self.protocol("WM_DELETE_WINDOW", self.withdraw)
        self._opt_thread = None
        self._build()
        self.withdraw()

    def _build(self):
        make_titlebar(self, "Оптимальна схема армування волокон (0°/90°/+ϕ/−ϕ)")

        info = tk.Frame(self, bg=CLR["info_bg"], padx=10, pady=6); info.pack(fill="x")
        tk.Label(info, font=F_SML, bg=CLR["info_bg"], fg="#444",
                 wraplength=820, justify="left", text=(
            "ℹ Задайте лише НАВАНТАЖЕННЯ, коефіцієнт запасу та максимальну температуру. "
            "Програма автоматично обирає ОПТИМАЛЬНЕ ВОЛОКНО (з 6 типів), МАТРИЦЮ (з 7) "
            "та СХЕМУ УКЛАДКИ {0°/90°/+ϕ/−ϕ} з мінімальною масою при дотриманні всіх "
            "обмежень міцності та температури. Кути ϕ — стандартні: 15°/30°/45°/60°/75°. "
        )).pack(anchor="w")

        outer = tk.Frame(self, bg=CLR["bg"], padx=10, pady=6); outer.pack(fill="both", expand=True)
        left = tk.LabelFrame(outer, text="Вхідні дані (задає користувач)", bg=CLR["bg"],
                             font=F_SMB, fg=CLR["accent"])
        left.pack(side="left", fill="y", padx=(0,6))

        self.vars = {}
        sections = [
            ("Навантаження (погонні зусилля, Н/мм)", [
                ("Nx",       "Nx  — по осі x, Н/мм",    LAYUP_DEFAULTS["Nx"]),
                ("Ny",       "Ny  — по осі y, Н/мм",    LAYUP_DEFAULTS["Ny"]),
                ("qxy",      "qxy — зсувне, Н/мм",      LAYUP_DEFAULTS["qxy"]),
            ]),
            ("Умови проектування", [
                ("k_safety", "Коефіцієнт запасу k  (≥1.0)", LAYUP_DEFAULTS["k_safety"]),
                ("T_max",    "Макс. температура, °C",        LAYUP_DEFAULTS["T_max"]),
            ]),
            ("Розмір плити", [
                ("plate_L",  "Довжина L, мм",            LAYUP_DEFAULTS["plate_L"]),
                ("plate_W",  "Ширина W, мм",             LAYUP_DEFAULTS["plate_W"]),
            ]),
        ]
        row = 0
        for sec_name, fields in sections:
            tk.Label(left, text=sec_name, bg=CLR["group_bg"], fg=CLR["accent"],
                     font=F_SMB, anchor="w", padx=4, pady=2).grid(
                row=row, column=0, columnspan=2, sticky="ew", pady=(6,2))
            row += 1
            for key, lbl, val in fields:
                tk.Label(left, text=lbl, bg=CLR["bg"], font=F_SML, anchor="w").grid(
                    row=row, column=0, sticky="w", padx=8, pady=2)
                v = tk.DoubleVar(value=val); self.vars[key] = v
                tk.Entry(left, textvariable=v, width=12, font=F_MONO,
                         justify="center", bg=CLR["entry_bg"], relief="sunken",
                         bd=1).grid(row=row, column=1, padx=6, pady=2)
                row += 1

        info2 = tk.Frame(left, bg=CLR["info_bg"], padx=6, pady=4)
        info2.grid(row=row, column=0, columnspan=2, sticky="ew", pady=(10,4))
        tk.Label(info2, text="Програма автоматично підбирає:", bg=CLR["info_bg"],
                 font=F_SMB, fg=CLR["accent"], anchor="w").pack(anchor="w")
        for line in ["• Тип волокна (6 варіантів)",
                     "• Тип матриці (7 варіантів)",
                     "• Товщини шарів δ1..δ4, мм",
                     "• Об'ємну частку волокна Vf",
                     "• Кут перехресних шарів ϕ"]:
            tk.Label(info2, text=line, bg=CLR["info_bg"],
                     font=F_SML, fg="#333", anchor="w").pack(anchor="w")
        row += 1

        method_fr = tk.Frame(left, bg=CLR["bg"], pady=4)
        method_fr.grid(row=row, column=0, columnspan=2, sticky="ew", padx=4, pady=(10,4))
        tk.Label(method_fr, text="Метод оптимізації:", bg=CLR["bg"],
                 font=F_SMB, fg=CLR["accent"]).pack(anchor="w")
        self.method = tk.StringVar(value="HIPSO")
        ttk.Combobox(method_fr, textvariable=self.method,
                     values=["HIPSO","GA","PSO","SA"],
                     state="readonly", width=10, font=F_LBL).pack(anchor="w", pady=2)
        styled_btn(method_fr, "Розрахувати (HIPSO)", self._on_run,
                   primary=True, width=22).pack(pady=(10,2))
        styled_btn(method_fr, " Порівняти всі методи", self._on_compare,
                   width=22).pack(pady=2)
        row += 1

        right = tk.LabelFrame(outer, text="Результат оптимізації", bg=CLR["bg"],
                              font=F_SMB, fg=CLR["accent"])
        right.pack(side="left", fill="both", expand=True)

        mat_fr = tk.LabelFrame(right, text="Оптимальний вибір матеріалів",
                               bg=CLR["info_bg"], font=F_SMB, fg=CLR["accent"])
        mat_fr.pack(fill="x", padx=4, pady=(4,2))
        self.mat_lbls = {}
        for key, lbl in [("fiber",  "Волокно:"),
                          ("matrix", "Матриця:"),
                          ("Vf_pct", "Vf (частка волокна):"),
                          ("phi",    "Кут ϕ перехресних шарів:")]:
            fr = tk.Frame(mat_fr, bg=CLR["info_bg"]); fr.pack(fill="x", padx=6, pady=1)
            tk.Label(fr, text=lbl, bg=CLR["info_bg"], font=F_SMB, width=28,
                     anchor="w").pack(side="left")
            v = tk.Label(fr, text="—", bg=CLR["info_bg"], font=F_MNB,
                         fg=CLR["accent"], anchor="w")
            v.pack(side="left")
            self.mat_lbls[key] = v

        opt_fr = tk.Frame(right, bg=CLR["bg"]); opt_fr.pack(fill="x", padx=4, pady=2)
        self.opt_lbls = {}
        opt_rows = [
            ("delta_total", "δ_Σ (загальна товщина), мм"),
            ("n_total",     "Загальна кількість шарів, шт"),
            ("mass",        "Маса пакета, кг/м²"),
            ("plate_mass",  "Маса виробу (плити), кг"),
            ("plate_cost",  "Вартість виробу, грн"),
            ("Ex",          "Ex пакета, МПа"),
            ("Ey",          "Ey пакета, МПа"),
            ("Gxy",         "Gxy пакета, МПа"),
            ("balance",     "Баланс Ex/Ey  vs  Nx/Ny"),
            ("Tg",          "Tg матриці, °C"),
            ("status",      "Статус міцнісних обмежень"),
        ]
        for r, (key, lbl) in enumerate(opt_rows):
            bg = CLR["row_even"] if r % 2 == 0 else CLR["row_odd"]
            tk.Label(opt_fr, text=lbl, bg=bg, font=F_SML, anchor="w").grid(
                row=r, column=0, sticky="ew", padx=2, pady=1)
            v = tk.Label(opt_fr, text="—", bg=bg, font=F_MNB, fg=CLR["accent"],
                         width=32, anchor="e", wraplength=300)
            v.grid(row=r, column=1, sticky="ew", padx=2, pady=1)
            self.opt_lbls[key] = v
        opt_fr.columnconfigure(0, weight=1)

        layers_fr = tk.LabelFrame(right, text="Шари (тип, товщина, кількість, напруження)",
                                  bg=CLR["bg"], font=F_SMB, fg=CLR["accent"])
        layers_fr.pack(fill="both", expand=True, padx=4, pady=4)
        self.layers_tbl = tk.Frame(layers_fr, bg=CLR["bg"])
        self.layers_tbl.pack(fill="both", expand=True, padx=2, pady=2)
        self._render_layers_header()

        self.status = tk.Label(self, text="Готовий до розрахунку", bg=CLR["info_bg"],
                               font=F_SML, fg=CLR["accent"], anchor="w", padx=12, pady=6)
        self.status.pack(fill="x", padx=10, pady=(0,4))

        bot = tk.Frame(self, bg=CLR["bg"], pady=6, padx=12); bot.pack(fill="x")
        styled_btn(bot, "Закрити", self.withdraw, width=12).pack(side="right")

    def _render_layers_header(self):
        for w in self.layers_tbl.winfo_children(): w.destroy()
        hdr = ["Шар", "ϕ, °", "δᵢ, мм", "Nᵢ", "σ1, МПа", "σ2, МПа", "τ12, МПа", "OK?"]
        widths = [5, 7, 8, 5, 10, 10, 10, 5]
        for c, (h, w) in enumerate(zip(hdr, widths)):
            tk.Label(self.layers_tbl, text=h, bg=CLR["header_bg"], fg=CLR["header_fg"],
                     font=F_HDR, width=w, relief="groove", bd=1, padx=2, pady=2).grid(
                row=0, column=c, padx=1, pady=1, sticky="nsew")

    def _get_props(self):
        return {
            "Nx":       self.vars["Nx"].get(),
            "Ny":       self.vars["Ny"].get(),
            "qxy":      self.vars["qxy"].get(),
            "k_safety": max(1.0, self.vars["k_safety"].get()),
            "T_max":    self.vars["T_max"].get(),
            "t_layer":  LAYUP_DEFAULTS["t_layer"],
            "plate_L":  max(1.0, self.vars["plate_L"].get()),
            "plate_W":  max(1.0, self.vars["plate_W"].get()),
        }

    def _params_for_method(self, method):

        return {
            "HIPSO": {"nPop":70,  "nGroups":5, "z":13, "f":11, "cmax":5,
                      "a":0.75, "b":1.50, "c":1.66, "pmut":0.95, "maxIter":500},
            "GA":    {"nPop":40,  "pmut":0.12, "maxIter":120},
            "PSO":   {"nPop":30,  "maxIter":100},
            "SA":    {"maxIter":6000},
        }[method]

    def _on_run(self):
        if self._opt_thread and self._opt_thread.is_alive():
            messagebox.showinfo("Розрахунок", "Завдання вже виконується."); return
        method = self.method.get()
        props  = self._get_props()
        params = self._params_for_method(method)
        self.status.config(text=f"⚙ Виконується {method}… Оптимізуємо волокно, матрицю та схему укладки.")

        def worker():
            seed_val = int(abs(props["Nx"]*7 + props["Ny"]*13 +
                               props["qxy"]*17 + props["k_safety"]*1000 +
                               props["T_max"]*3)) % (2**31)
            random.seed(seed_val)
            t0 = time.time()
            opt = LayupOptimizer(method, params, props)
            best_z, best_f = opt.run()
            elapsed = time.time() - t0
            res = fiber_layup_analysis(best_z, props)
            self.after(0, self._show_result, method, best_z, best_f, res, elapsed)

        self._opt_thread = threading.Thread(target=worker, daemon=True)
        self._opt_thread.start()

    def _on_compare(self):
        if self._opt_thread and self._opt_thread.is_alive():
            messagebox.showinfo("Порівняння", "Завдання вже виконується."); return
        N = 5
        props = self._get_props()
        self.status.config(text=f" Порівняння методів (N={N} запусків на метод)…")

        def worker():

            seed_val = int(abs(props["Nx"]*7 + props["Ny"]*13 +
                               props["qxy"]*17 + props["k_safety"]*1000 +
                               props["T_max"]*3)) % (2**31)
            random.seed(seed_val)
            results = {}
            for method in ["GA", "PSO", "SA", "HIPSO"]:
                params = self._params_for_method(method)
                fits = []; best_z_list = []
                for run_i in range(N):
                    self.after(0, self.status.config,
                               {"text": f" {method}: запуск {run_i+1}/{N}…"})
                    opt = LayupOptimizer(method, params, props)
                    bz, bf = opt.run()
                    fits.append(bf); best_z_list.append(bz)
                idx_b = fits.index(min(fits))
                results[method] = {"fits": fits,
                                   "best_z": best_z_list[idx_b],
                                   "best_f": min(fits)}
            self.after(0, self._show_comparison, results, props)

        self._opt_thread = threading.Thread(target=worker, daemon=True)
        self._opt_thread.start()

    def _layer_ok(self, L, res, tol=0.01):

        if L["is_empty"]: return True
        return (abs(L["sig1"]) <= res["sig1_allow"] * (1 + tol) and
                abs(L["sig2"]) <= res["sig2_allow"] * (1 + tol) and
                abs(L["tau12"]) <= res["tau12_allow"] * (1 + tol))

    def _show_result(self, method, best_z, best_f, res, elapsed):
        if not res["valid"]:
            self.status.config(text=f"❌ {res.get('reason','Помилка розрахунку')}")
            return

        self.mat_lbls["fiber"].config(
            text=f"{res['fiber_name']}", fg=CLR["best"])
        self.mat_lbls["matrix"].config(
            text=f"{res['matrix_name']}", fg=CLR["best"])
        self.mat_lbls["Vf_pct"].config(
            text=f"{res['Vf']*100:.1f} %", fg=CLR["accent"])
        self.mat_lbls["phi"].config(
            text=f"{res['phi_deg']:.1f}°", fg=CLR["accent"])

        self.opt_lbls["delta_total"].config(text=f"{res['delta_total']:.3f}")
        self.opt_lbls["n_total"].config(text=f"{res['n_total']}")
        self.opt_lbls["mass"].config(text=f"{res['mass_kg_m2']:.3f}")

        plate_L = self.vars["plate_L"].get()
        plate_W = self.vars["plate_W"].get()
        area_m2 = (plate_L / 1000.0) * (plate_W / 1000.0)
        plate_mass_kg = res['mass_kg_m2'] * area_m2
        fb = FIBERS[res["fiber_idx"]]; mt = MATRICES[res["matrix_idx"]]
        Vf = res["Vf"]
        rho_f_kgm3 = fb["rho"] * 1000.0
        rho_m_kgm3 = mt["rho"] * 1000.0
        m_fiber_kg  = (res['delta_total'] / 1000.0) * Vf * rho_f_kgm3 * area_m2
        m_matrix_kg = (res['delta_total'] / 1000.0) * (1 - Vf) * rho_m_kgm3 * area_m2
        plate_cost = m_fiber_kg * fb["price"] + m_matrix_kg * mt["price"]
        self.opt_lbls["plate_mass"].config(
            text=f"{plate_mass_kg:.3f}  ({plate_L:.0f}×{plate_W:.0f} мм)")
        self.opt_lbls["plate_cost"].config(text=f"{plate_cost:,.0f}".replace(",", " "))

        self.opt_lbls["Ex"].config(text=f"{res['Ex']:.0f}")
        self.opt_lbls["Ey"].config(text=f"{res['Ey']:.0f}")
        self.opt_lbls["Gxy"].config(text=f"{res['Gxy']:.0f}")

        Nx = self.vars["Nx"].get(); Ny = self.vars["Ny"].get()
        ratio_ExEy = res["Ex"] / max(res["Ey"], 1e-9)
        if Ny < 1e-6:
            balance_txt = f"Ex/Ey = {ratio_ExEy:.1f}  (одновісн. Y)"
            balance_color = CLR["best"] if ratio_ExEy > 1.5 else CLR["warn"]
        elif Nx < 1e-6:
            ratio_EyEx = res["Ey"] / max(res["Ex"], 1e-9)
            balance_txt = f"Ey/Ex = {ratio_EyEx:.1f}  (одновісн. X)"
            balance_color = CLR["best"] if ratio_EyEx > 1.5 else CLR["warn"]
        else:
            ratio_NxNy = Nx / Ny
            ratio_dev = abs(math.log(ratio_ExEy / max(ratio_NxNy, 1e-9)))
            balance_color = (CLR["best"] if ratio_dev < 0.15 else
                             ("#d97706" if ratio_dev < 0.4 else CLR["warn"]))
            balance_txt = f"{ratio_ExEy:.2f}  ↔  {ratio_NxNy:.2f}"
        self.opt_lbls["balance"].config(text=balance_txt, fg=balance_color)

        self.opt_lbls["Tg"].config(
            text=f"{res['Tg_matrix']:.0f}  (запас {res['Tg_margin']:+.0f}°C)")

        all_layers_ok = all(self._layer_ok(L, res) for L in res["layers"])
        temp_ok = res["Tg_margin"] >= -1.0
        if all_layers_ok and temp_ok:
            self.opt_lbls["status"].config(text="✔ ВСІ ОБМЕЖЕННЯ ВИКОНАНО",
                                           fg=CLR["best"])
        elif not temp_ok:
            self.opt_lbls["status"].config(
                text=f"✗ Tg матриці недостатній ({res['Tg_margin']:+.0f}°C)",
                fg=CLR["warn"])
        else:
            self.opt_lbls["status"].config(
                text="⚠ Не всі шари в межах міцності", fg=CLR["warn"])

        self._render_layers_header()
        for ridx, L in enumerate(res["layers"], start=1):
            bg = CLR["row_even"] if ridx % 2 == 0 else CLR["row_odd"]
            if L["is_empty"]:
                cells_text = [f"{L['i']}", f"{L['angle_deg']:+.1f}", "—", "0",
                              "—", "—", "—", "○"]
                colors = ["#999"]*8
            else:
                ok = self._layer_ok(L, res)
                cells_text = [
                    f"{L['i']}",
                    f"{L['angle_deg']:+.1f}",
                    f"{L['delta']:.3f}",
                    f"{L['n_layers']}",
                    f"{L['sig1']:.1f}",
                    f"{L['sig2']:.2f}",
                    f"{L['tau12']:.2f}",
                    "✔" if ok else "✗",
                ]
                colors = ["#222"]*7 + [CLR["best"] if ok else CLR["warn"]]
            for c, (txt, fg) in enumerate(zip(cells_text, colors)):
                tk.Label(self.layers_tbl, text=txt, bg=bg,
                         font=F_MONO if c < 7 else F_BLD,
                         fg=fg, width=[5,7,8,5,10,10,10,5][c],
                         anchor="center", relief="ridge",
                         bd=1, padx=2, pady=4).grid(
                    row=ridx, column=c, padx=1, pady=1, sticky="nsew")

        self.status.config(text=(
            f"✔ {method}: {res['fiber_name']} / {res['matrix_name']}  "
            f"δΣ={res['delta_total']:.3f} мм ({res['n_total']} шарів)  "
            f"Vf={res['Vf']*100:.1f}%  ϕ={res['phi_deg']:.1f}°  "
            f"час={elapsed:.2f} с"
        ))

    def _show_comparison(self, results, props):
        global_best = min(r["best_f"] for r in results.values())
        max_sigma   = max((statistics.stdev(r["fits"]) if len(r["fits"])>1 else 1e-9)
                          for r in results.values()) or 1.0

        lines = ["="*90,
                 "  ПОРІВНЯННЯ МЕТОДІВ ОПТИМІЗАЦІЇ СХЕМИ АРМУВАННЯ",
                 "  (волокно + матриця + схема укладки — одночасно)",
                 f"  Поріг успіху: f ≤ 1.005 × F_global (по всіх методах)",
                 "="*90,
                 f"  {'Метод':7} {'M{F}':>10} {'σ{F}':>10} {'F_best':>10} "
                 f"{'P,%':>7} {'Score':>9}  {'Примітка'}",
                 "  " + "-"*84]

        scored = {}
        for m in ["HIPSO","GA","PSO","SA"]:
            r = results[m]
            mean_f = statistics.mean(r["fits"])
            stdev  = statistics.stdev(r["fits"]) if len(r["fits"]) > 1 else 0
            P = 100 * sum(1 for f in r["fits"] if f <= global_best*1.005) / len(r["fits"])
            f_norm   = r["best_f"] / max(global_best, 1e-9)
            sig_norm = stdev / max_sigma
            score = 0.40*f_norm + 0.40*(1-P/100) + 0.20*sig_norm
            scored[m] = {"score": score, "P": P, "f_norm": f_norm,
                         "mean_f": mean_f, "stdev": stdev}

        winner = min(scored.items(), key=lambda kv: kv[1]["score"])[0]

        for m in ["HIPSO","GA","PSO","SA"]:
            r = results[m]
            s = scored[m]
            mark = "★" if m == winner else " "
            note = f"{mark} переможець" if m == winner else ""
            lines.append(
                f"  {m:7} {s['mean_f']:10.4f} {s['stdev']:10.4f} {r['best_f']:10.4f} "
                f"{s['P']:7.1f} {s['score']:9.4f}  {note}")

        lines += ["  " + "-"*84,
                  f"  ★ ПЕРЕМОЖЕЦЬ: {winner}  (Score = {scored[winner]['score']:.4f},  "
                  f"P = {scored[winner]['P']:.1f}%,  F_norm = {scored[winner]['f_norm']:.4f})",
                  ""]

        bz  = results[winner]["best_z"]
        rz  = fiber_layup_analysis(bz, props)
        if rz["valid"]:
            plate_L = props["plate_L"]; plate_W = props["plate_W"]
            area_m2 = (plate_L / 1000.0) * (plate_W / 1000.0)
            plate_mass = rz['mass_kg_m2'] * area_m2
            fb = FIBERS[rz["fiber_idx"]]; mt = MATRICES[rz["matrix_idx"]]
            Vf_val = rz["Vf"]
            m_f  = (rz['delta_total']/1000.0)*Vf_val*fb["rho"]*1000.0*area_m2
            m_m  = (rz['delta_total']/1000.0)*(1-Vf_val)*mt["rho"]*1000.0*area_m2
            plate_cost = m_f * fb["price"] + m_m * mt["price"]

            d_pm = bz[2]
            lines += [
                f"  Оптимальний результат {winner}:",
                f"    Волокно:  {rz['fiber_name']}   ({fb['price']:.0f} грн/кг)",
                f"    Матриця:  {rz['matrix_name']}   ({mt['price']:.0f} грн/кг)",
                f"    Схема:    δ_0={bz[0]:.3f} мм  δ_90={bz[1]:.3f} мм  "
                f"δ_+ϕ=δ_-ϕ={d_pm:.3f} мм",
                f"    Vf={Vf_val*100:.1f}%   ϕ={rz['phi_deg']:.1f}°   "
                f"(snap зі стандартних 15/30/45/60/75)",
                f"    δΣ = {rz['delta_total']:.3f} мм   N = {rz['n_total']} шарів",
                f"    Маса пакета = {rz['mass_kg_m2']:.3f} кг/м²",
                f"    Плита {plate_L:.0f}×{plate_W:.0f} мм:  "
                f"маса = {plate_mass:.2f} кг,  вартість = {plate_cost:,.0f} грн".replace(",", " "),
            ]
            all_ok = all(self._layer_ok(L, rz) for L in rz["layers"]) and rz["Tg_margin"] >= -1.0
            status_txt = ("✔ ВСІ ОБМЕЖЕННЯ ВИКОНАНО" if all_ok
                          else "⚠ Не всі обмеження виконано — збільште δ або змініть матеріал")
            lines.append(f"    Статус міцності: {status_txt}")

        text = "\n".join(lines)
        win = tk.Toplevel(self)
        win.title(f"Порівняння методів — Переможець: {winner}")
        win.configure(bg=CLR["bg"])
        tk.Label(win, text=text, bg=CLR["bg"], font=F_MONO, justify="left",
                 anchor="nw", padx=12, pady=12).pack(fill="both", expand=True)
        styled_btn(win, "Закрити", win.destroy, width=12).pack(pady=8)

        best_f = results[winner]["best_f"]
        res    = fiber_layup_analysis(results[winner]["best_z"], props)
        self._show_result(winner, results[winner]["best_z"], best_f, res, 0.0)
        self.status.config(text=(
            f" Порівняння завершено. Переможець: {winner}  "
            f"(Score={scored[winner]['score']:.4f})  "
            f"Волокно: {rz['fiber_name']}  Матриця: {rz['matrix_name']}"
            if rz["valid"] else f"✔ Порівняння завершено. Переможець: {winner}"
        ))

ALGORITHMS = {"HIPSO":HIPSO, "GA":GA, "PSO":PSO, "SA":SA}


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("СППР — Оптимізація рецептури ПКМ")
        self.configure(bg=CLR["title_bg"]); self.resizable(False, False)
        self._stop_event = threading.Event()
        self._opt_thread: Optional[threading.Thread] = None
        self._build_main()
        self._create_windows()
        self._position_windows()

    def _build_main(self):
        hdr = tk.Frame(self, bg=CLR["title_bg"], pady=12, padx=20); hdr.pack(fill="x")
        tk.Label(hdr, text="⬡", bg=CLR["title_bg"], fg="#fff",
                 font=("Segoe UI", 28)).pack(side="left")
        info = tk.Frame(hdr, bg=CLR["title_bg"]); info.pack(side="left", padx=10)
        tk.Label(info, text="СППР — Оптимізація рецептури полімерних композитних матеріалів",
                 bg=CLR["title_bg"], fg="#fff", font=F_TTL).pack(anchor="w")
        tk.Label(info, text="HIPSO  ·  GA  ·  PSO  ·  Simulated Annealing  ·  11 компонентів  ·  8 властивостей",
                 bg=CLR["title_bg"], fg="#aac0e8", font=F_SML).pack(anchor="w")
        self.status_var = tk.StringVar(value="Готовий до роботи")
        tk.Label(hdr, textvariable=self.status_var, bg=CLR["title_bg"],
                 fg="#aac0e8", font=F_SML).pack(side="right")

        btn_fr = tk.Frame(self, bg="#e8edf5", pady=6, padx=12); btn_fr.pack(fill="x")
        for txt, cmd in [
            (" Початкові дані",     self._show_initial),
            (" Параметри методу",   self._show_params),
            (" Збіжність",          self._show_conv),
            (" Результати",         self._show_result),
            (" Порівняння методів", self._show_comp),
            (" Схема армування",    self._show_layup),
            ("Зупинити",            self._stop_opt),
        ]:
            danger = "Зупинити" in txt
            styled_btn(btn_fr, txt, cmd, danger=danger, width=20).pack(
                side="left", padx=4, pady=2)

    def _create_windows(self):
        self.win_data   = WindowInitialData(self, self)
        self.win_prim   = WindowPrimary(self)
        self.win_params = WindowParams(self, self)
        self.win_work   = WindowWork(self)
        self.win_result = WindowResult(self)
        self.win_conv   = WindowConvergence(self)
        self.win_comp   = WindowComparison(self)
        self.win_layup  = WindowFiberLayup(self, self)

    def _position_windows(self):
        self.update_idletasks()
        sw, sh = self.winfo_screenwidth(), self.winfo_screenheight()
        self.geometry(f"+{max(0, sw//2 - 360)}+10")
        self.win_data.geometry("+10+90")
        self.win_params.geometry("+10+660")
        self.win_work.geometry("+760+90")
        self.win_conv.geometry("+760+340")
        self.win_result.geometry("+10+90")
        self.win_comp.geometry("+760+700")
        self.win_prim.geometry("+450+250")
        self.win_layup.geometry("+200+90")

    def _show_initial(self): self.win_data.deiconify(); self.win_data.lift()
    def _show_params(self):  self.win_params.deiconify(); self.win_params.lift()
    def _show_conv(self):    self.win_conv.deiconify(); self.win_conv.lift()
    def _show_result(self):  self.win_result.deiconify(); self.win_result.lift()
    def _show_comp(self):    self.win_comp.deiconify(); self.win_comp.lift()
    def _show_layup(self):   self.win_layup.deiconify(); self.win_layup.lift()

    def show_primary(self, x, prices, tech): self.win_prim.update_data(x, prices, tech)

    def _is_running(self):
        return self._opt_thread and self._opt_thread.is_alive()

    def start_optimization(self):
        if self._is_running():
            messagebox.showinfo("Оптимізація", "Завдання вже виконується.")
            return
        self._stop_event.clear()
        method = self.win_params.get_method()
        params = self.win_params.get_params()
        prices = self.win_data.get_prices()
        tech   = self.win_data.get_tech()
        self.win_work.show()
        self.status_var.set(f"⚙ Виконується {method}...")
        t0 = time.time()
        def cb(it, bf, af, M, bx):
            self.after(0, self.win_work.update_data, method, it, bf, af, M, time.time()-t0)
        def worker():
            solver = ALGORITHMS[method](params, prices, tech, callback=cb,
                                         stop_event=self._stop_event)
            best_x, best_f = solver.run()
            elapsed = time.time() - t0
            self.after(0, self._on_done, method, best_x, best_f, prices, tech,
                       len(solver.history_best), elapsed,
                       solver.history_best, solver.history_avg)
        self._opt_thread = threading.Thread(target=worker, daemon=True)
        self._opt_thread.start()

    def _on_done(self, method, best_x, best_f, prices, tech, niters, elapsed,
                 hist_best, hist_avg):
        self.win_result.update_data(method, best_x, best_f, prices, tech, niters, elapsed)
        self.win_conv.update_single(method, hist_best, hist_avg)
        self.status_var.set(f"✔ {method}: F={best_f:.4f}, t={elapsed:.2f} с")

    def start_comparison(self):
        if self._is_running():
            messagebox.showinfo("Порівняння", "Завдання вже виконується.")
            return
        N_RUNS = 8
        prices = self.win_data.get_prices()
        tech   = self.win_data.get_tech()
        self._stop_event.clear()
        self.status_var.set(f" Порівняння (по {N_RUNS} запусків)...")

        params_each = {
            "HIPSO": {"nPop":80, "nGroups":5, "z":11, "f":13, "cmax":5,
                      "a":0.77, "b":1.53, "c":1.64, "pmut":0.95, "maxIter":500},
            "GA":    {"nPop":50, "pmut":0.10, "maxIter":150},
            "PSO":   {"nPop":30, "maxIter":120},
            "SA":    {"maxIter":12000},
        }
        results = {m: {"fits":[], "best":float("inf"), "time":0.0,
                       "best_history":[]} for m in ALGORITHMS}

        def worker():
            t_total = time.time()
            for method, AlgClass in ALGORITHMS.items():
                if self._stop_event.is_set(): break
                times_acc = 0.0; best_run_history = None
                for run in range(N_RUNS):
                    if self._stop_event.is_set(): break
                    self.after(0, self.status_var.set,
                               f" {method}: запуск {run+1}/{N_RUNS}…")
                    t0 = time.time()
                    solver = AlgClass(params_each[method], prices, tech,
                                      callback=None, stop_event=self._stop_event)
                    _, bf = solver.run()
                    elapsed_run = time.time() - t0
                    times_acc += elapsed_run
                    results[method]["fits"].append(bf)
                    if bf < results[method]["best"]:
                        results[method]["best"] = bf
                        best_run_history = solver.history_best[:]
                results[method]["time"] = times_acc / max(1, N_RUNS)
                results[method]["best_history"] = best_run_history or []
            self.after(0, self._on_compare_done, results, time.time()-t_total)

        self._opt_thread = threading.Thread(target=worker, daemon=True)
        self._opt_thread.start()

    def _on_compare_done(self, results, total_time):
        self.win_comp.update_data(results)
        self.win_conv.update_compare({m: r["best_history"] for m, r in results.items()})
        global_best = min(r["best"] for r in results.values())
        max_sigma = max((statistics.stdev(r["fits"]) if len(r["fits"])>1 else 0)
                        for r in results.values()) or 1.0
        scores = {}
        for m, r in results.items():
            stdev_f = statistics.stdev(r["fits"]) if len(r["fits"]) > 1 else 0
            success = 100 * sum(1 for f in r["fits"] if f <= global_best*1.005) / len(r["fits"])
            scores[m] = 0.40*r["best"]/global_best + 0.40*(1-success/100) + 0.20*stdev_f/max_sigma
        winner = min(scores.items(), key=lambda kv: kv[1])[0]
        self.status_var.set(
            f"✔ Завершено за {total_time:.1f} с. Переможець: {winner} "
            f"(score={scores[winner]:.4f})")

    def _stop_opt(self):
        self._stop_event.set()
        self.status_var.set(" Зупинено користувачем")


if __name__ == "__main__":
    random.seed()
    app = App()
    app.mainloop()