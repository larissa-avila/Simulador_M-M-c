"""
experimentos.py
Roda os cenários do artigo usando o simulador em C (simulador/mmc_exp),
compara com a teoria do M/M/c (Erlang C), calcula intervalos de confiança
e gera as tabelas (CSV) e figuras (PDF) usadas no artigo.

Uso (a partir da pasta do projeto):
    gcc -O2 -o simulador/mmc_exp simulador/mmc_exp.c -lm
    python3 experimentos/experimentos.py
"""

import math
import os
import subprocess

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIM = os.path.join(RAIZ, "simulador", "mmc_exp.exe" if os.name == "nt" else "mmc_exp")
FIG = os.path.join(RAIZ, "figuras")
FIG2 = os.path.join(RAIZ, "figuras_2col")
DADOS = os.path.join(RAIZ, "dados")
os.makedirs(FIG, exist_ok=True)
os.makedirs(FIG2, exist_ok=True)
os.makedirs(DADOS, exist_ok=True)

COLUNAS = ["rho", "EN", "EW", "ENq", "EWq", "Pespera", "lambda_obs",
           "erro_little", "chegadas", "maxN"]

# ---------------------------------------------------------------- estilo
COR = ["#257de0", "#f47230", "#00b894"]   # azul, laranja, verde-água
TEORIA = "#333333"
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.2,
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#dddddd",
    "grid.linewidth": 0.6,
    "lines.linewidth": 1.6,
    "legend.frameon": False,
    "figure.figsize": (4.0, 2.55),
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
})

semente_global = [1000]


def proxima_semente():
    semente_global[0] += 1
    return semente_global[0]


# ---------------------------------------------------------------- simulação
def simular(media_cheg, media_atend, c, T, semente=None, trace=False, T_aquec=0.0):
    """Roda o simulador em C uma vez e devolve (dicionário de métricas, histograma, trace)."""
    if semente is None:
        semente = proxima_semente()
    args = [SIM, str(media_cheg), str(media_atend), str(c), str(T), str(semente)]
    if T_aquec > 0.0:
        args.append(str(T_aquec))
    if trace:
        args.append("trace")
    r = subprocess.run(args, capture_output=True, text=True, check=True)
    linhas = r.stdout.strip().split("\n")
    met = dict(zip(COLUNAS, map(float, linhas[0].split(","))))
    hist = np.array(list(map(float, linhas[1].split(",")[1:])))
    tr = None
    if trace:
        tr = np.array([list(map(float, l.split(","))) for l in r.stderr.strip().split("\n")])
    return met, hist, tr


def replicar(media_cheg, media_atend, c, T, n_rep, T_aquec=0.0):
    """Roda n_rep replicações independentes e devolve um DataFrame (uma linha por replicação)."""
    linhas, hists = [], []
    for _ in range(n_rep):
        m, h, _ = simular(media_cheg, media_atend, c, T, T_aquec=T_aquec)
        linhas.append(m)
        hists.append(h)
    return pd.DataFrame(linhas), np.array(hists)


def ic95(x):
    """Média e meia-largura do intervalo de confiança de 95% (t de Student)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    media = x.mean()
    if n < 2:
        return media, 0.0
    h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / math.sqrt(n)
    return media, h


def replicacoes_necessarias(S, h_meta):
    """
    Calcula o número m de replicações para meia-largura desejada h_meta (IC 95%)
    resolvendo m = ceil((t_{0,975; m-1} * S / h_meta)^2) por ponto fixo a partir de z = 1,960
    (Raj Jain, 1991, cap. 25).
    """
    z = stats.norm.ppf(0.975)
    m_exato = (z * S / h_meta) ** 2
    m = max(2, math.ceil(m_exato))
    passos = [dict(tentativa=1, gl="inf (z)", critico=z, m_exato=m_exato, m=m)]
    vistos = {m}
    tentativa = 1
    while True:
        tentativa += 1
        t_crit = stats.t.ppf(0.975, m - 1)
        m_exato = (t_crit * S / h_meta) ** 2
        novo_m = max(2, math.ceil(m_exato))
        passos.append(dict(tentativa=tentativa, gl=str(m - 1), critico=t_crit,
                           m_exato=m_exato, m=novo_m))
        if novo_m == m:
            return novo_m, passos
        if novo_m in vistos:
            return max(m, novo_m), passos
        vistos.add(novo_m)
        m = novo_m


def media_movel_centrada(tempos, serie, k):
    """Suaviza uma série com janela centrada de 2k + 1 pontos (Raj Jain, 1991, cap. 25)."""
    janela = 2 * k + 1
    pesos = np.ones(janela, dtype=float) / janela
    suavizada = np.convolve(serie, pesos, mode="valid")
    return tempos[k:len(tempos) - k], suavizada


# ---------------------------------------------------------------- teoria M/M/c
def teoria_mmc(lam, mu, c):
    """Valores teóricos do M/M/c (fórmula de Erlang C)."""
    a = lam / mu          # carga oferecida (Erlangs)
    rho = a / c
    if rho >= 1:
        return None
    soma = sum(a**k / math.factorial(k) for k in range(c))
    ultimo = a**c / (math.factorial(c) * (1 - rho))
    p0 = 1.0 / (soma + ultimo)
    pc = ultimo * p0                      # P(esperar) = Erlang C
    lq = pc * rho / (1 - rho)
    wq = lq / lam
    w = wq + 1 / mu
    l = lam * w
    return dict(rho=rho, EN=l, EW=w, ENq=lq, EWq=wq, Pespera=pc, p0=p0, a=a)


def pn_teorico(lam, mu, c, nmax):
    t = teoria_mmc(lam, mu, c)
    a, p0 = t["a"], t["p0"]
    p = []
    for n in range(nmax):
        if n < c:
            p.append(a**n / math.factorial(n) * p0)
        else:
            p.append(a**n / (math.factorial(c) * c**(n - c)) * p0)
    return np.array(p)


# ================================================================ E1: validação
def exp1_validacao(T=100_000, n_rep=30):
    print("E1: validação contra Erlang C")
    lam = 1.0
    linhas = []
    for c in [1, 2, 3, 5, 10]:
        for rho in [0.5, 0.8]:
            s = rho * c / lam          # tempo médio de atendimento que dá esse rho
            df, _ = replicar(1 / lam, s, c, T, n_rep)
            teo = teoria_mmc(lam, 1 / s, c)
            for met in ["rho", "EN", "EW", "ENq", "EWq", "Pespera"]:
                m, h = ic95(df[met])
                linhas.append(dict(c=c, rho_alvo=rho, metrica=met, media=m, ic=h,
                                   teorico=teo[met],
                                   erro_rel=100 * (m - teo[met]) / teo[met],
                                   contem=abs(m - teo[met]) <= h))
    res = pd.DataFrame(linhas)
    res.to_csv(os.path.join(DADOS, "e1_validacao.csv"), index=False)
    return res


# ================================================================ E2: variação de rho
def exp2_rho(T=100_000, n_rep=10):
    print("E2: variação da ocupação")
    lam = 1.0
    rhos = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95]
    linhas = []
    for c in [1, 2, 4]:
        for rho in rhos:
            s = rho * c / lam
            df, _ = replicar(1 / lam, s, c, T, n_rep)
            teo = teoria_mmc(lam, 1 / s, c)
            reg = dict(c=c, rho=rho, s=s)
            for met in ["EN", "EW", "ENq", "EWq", "Pespera"]:
                m, h = ic95(df[met])
                reg[met] = m
                reg[met + "_ic"] = h
                reg[met + "_teo"] = teo[met]
            # E[W] normalizado pelo tempo de atendimento (quantas "vezes" o atendimento)
            reg["EW_norm"] = reg["EW"] / s
            reg["EW_norm_teo"] = teo["EW"] / s
            linhas.append(reg)
    res = pd.DataFrame(linhas)
    res.to_csv(os.path.join(DADOS, "e2_rho.csv"), index=False)

    # Figura: E[W]/E[S] x rho
    fig, ax = plt.subplots()
    for i, c in enumerate([1, 2, 4]):
        d = res[res.c == c]
        ax.plot(d.rho, d.EW_norm_teo, color=COR[i], label=f"c = {c}")
        ax.errorbar(d.rho, d.EW_norm, yerr=d.EW_ic / d.s, fmt="o", ms=3.5,
                    color=COR[i], capsize=2, lw=1)
    ax.set_xlabel(r"Ocupação por servidor ($\rho$)")
    ax.set_ylabel(r"$E[W]\,/\,E[S]$")
    ax.set_yscale("log")
    ax.legend(title="Linhas: teoria | pontos: sim.", title_fontsize=7.5, fontsize=8)
    fig.savefig(os.path.join(FIG, "e2_ew_rho.pdf"))
    plt.close(fig)

    # Figura: P(espera) x rho
    fig, ax = plt.subplots()
    for i, c in enumerate([1, 2, 4]):
        d = res[res.c == c]
        ax.plot(d.rho, d.Pespera_teo, color=COR[i], label=f"c = {c}")
        ax.errorbar(d.rho, d.Pespera, yerr=d.Pespera_ic, fmt="o", ms=3.5,
                    color=COR[i], capsize=2, lw=1)
    ax.set_xlabel(r"Ocupação por servidor ($\rho$)")
    ax.set_ylabel("Probabilidade de esperar")
    ax.legend(title="Linhas: teoria | pontos: sim.", title_fontsize=7.5, fontsize=8)
    fig.savefig(os.path.join(FIG, "e2_pespera_rho.pdf"))
    plt.close(fig)
    return res


# ================================================================ E3: economia de escala
def exp3_escala(T=100_000, n_rep=10, c=4):
    print("E3: economia de escala")
    lam = 1.0
    rhos = [0.2, 0.4, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95]
    linhas = []
    for rho in rhos:
        s = rho * c / lam  # atendimento de cada servidor "lento"
        configs = {
            # nome: (media_chegadas, media_atendimento, servidores)
            "M/M/1 rápido": (1 / lam, s / c, 1),
            "M/M/4 fila única": (1 / lam, s, c),
            "4 filas M/M/1 separadas": (c / lam, s, 1),
        }
        for nome, (mc, ms, cc) in configs.items():
            df, _ = replicar(mc, ms, cc, T, n_rep)
            teo = teoria_mmc(1 / mc, 1 / ms, cc)
            mw, hw = ic95(df.EW)
            mq, hq = ic95(df.EWq)
            linhas.append(dict(rho=rho, config=nome, EW=mw, EW_ic=hw, EWq=mq, EWq_ic=hq,
                               EW_teo=teo["EW"], EWq_teo=teo["EWq"], Pespera_teo=teo["Pespera"]))
    res = pd.DataFrame(linhas)
    res.to_csv(os.path.join(DADOS, "e3_escala.csv"), index=False)

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.65), sharex=True)
    ordem = ["4 filas M/M/1 separadas", "M/M/4 fila única", "M/M/1 rápido"]
    for i, nome in enumerate(ordem):
        d = res[res.config == nome]
        for ax, met in zip(axs, ["EW", "EWq"]):
            ax.plot(d.rho, d[met + "_teo"], color=COR[i], label=nome)
            ax.errorbar(d.rho, d[met], yerr=d[met + "_ic"], fmt="o", ms=3.2,
                        color=COR[i], capsize=2, lw=1)
    axs[0].set_ylabel("Tempo médio no sistema $E[W]$")
    axs[1].set_ylabel("Tempo médio na fila $E[W_q]$")
    for ax in axs:
        ax.set_xlabel(r"Ocupação ($\rho$)")
        ax.set_yscale("log")
    axs[0].legend(fontsize=7.8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e3_escala.pdf"))
    plt.close(fig)
    return res


# ================================================================ E4: dimensionamento (Venda de ingressos - Vingadores: Doomsday)
def exp4_dimensionamento(T=2_000_000, n_rep=20):
    print("E4: dimensionamento (venda de ingressos - estreia de Vingadores: Doomsday)")
    media_cheg = 20.0   # 1 requisição a cada 20 ms (lambda = 50 req/s)
    media_atend = 160.0 # 160 ms por transação em cada worker -> carga a = 8 Erlangs
    lam, mu = 1 / media_cheg, 1 / media_atend
    linhas = []
    for c in range(9, 16):
        df, _ = replicar(media_cheg, media_atend, c, T, n_rep)
        teo = teoria_mmc(lam, mu, c)
        reg = dict(c=c)
        for met in ["rho", "EN", "ENq", "EWq", "Pespera", "maxN"]:
            m, h = ic95(df[met])
            reg[met] = m
            reg[met + "_ic"] = h
            if met in teo:
                reg[met + "_teo"] = teo[met]
        linhas.append(reg)
    res = pd.DataFrame(linhas)
    res.to_csv(os.path.join(DADOS, "e4_dimensionamento.csv"), index=False)

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.65))
    axs[0].plot(res.c, res.EWq_teo, color=COR[0], label="teoria")
    axs[0].errorbar(res.c, res.EWq, yerr=res.EWq_ic, fmt="o", ms=3.5, color=COR[0],
                    capsize=2, lw=1, label="simulação")
    axs[0].axhline(20.0, color=TEORIA, ls="--", lw=1)
    axs[0].text(14.9, 22.5, "meta SLA: 20 ms", ha="right", fontsize=7.8)
    axs[0].set_yscale("log")
    axs[0].set_ylabel("Espera média na fila (ms)")
    axs[1].plot(res.c, 100 * res.rho_teo, color=COR[1], label="ocupação")
    axs[1].plot(res.c, 100 * res.Pespera_teo, color=COR[2], label="P(esperar)")
    axs[1].errorbar(res.c, 100 * res.rho, yerr=100 * res.rho_ic, fmt="o", ms=3.5,
                    color=COR[1], capsize=2, lw=1)
    axs[1].errorbar(res.c, 100 * res.Pespera, yerr=100 * res.Pespera_ic, fmt="o", ms=3.5,
                    color=COR[2], capsize=2, lw=1)
    axs[1].set_ylabel("%")
    axs[1].legend(fontsize=7.8)
    axs[0].legend(fontsize=7.8)
    for ax in axs:
        ax.set_xlabel("Número de workers (c)")
        ax.set_xticks(range(9, 16))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e4_dimensionamento.pdf"))
    plt.close(fig)
    return res


# ================================================================ E5: convergência
def exp5_convergencia(n_rep=30):
    print("E5: convergência com o tempo de simulação")
    lam, c = 1.0, 3
    Ts = [100, 1_000, 10_000, 100_000, 1_000_000]
    linhas = []
    for rho in [0.5, 0.9]:
        s = rho * c / lam
        teo = teoria_mmc(lam, 1 / s, c)
        for T in Ts:
            df, _ = replicar(1 / lam, s, c, T, n_rep)
            m, h = ic95(df.EN)
            linhas.append(dict(rho=rho, T=T, EN=m, EN_ic=h, EN_teo=teo["EN"],
                               EN_dp=df.EN.std(ddof=1),
                               erro_rel=100 * (m - teo["EN"]) / teo["EN"],
                               ic_rel=100 * h / teo["EN"],
                               little_max=df.erro_little.abs().max()))
    res = pd.DataFrame(linhas)
    res.to_csv(os.path.join(DADOS, "e5_convergencia.csv"), index=False)

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.65))
    for i, rho in enumerate([0.5, 0.9]):
        d = res[res.rho == rho]
        axs[0].errorbar(d["T"], d.EN / d.EN_teo, yerr=d.EN_ic / d.EN_teo, fmt="o-",
                        ms=3.5, color=COR[i], capsize=2, lw=1.2, label=rf"$\rho$ = {rho}")
        axs[1].plot(d["T"], d.ic_rel, "o-", ms=3.5, color=COR[i], label=rf"$\rho$ = {rho}")
    axs[0].axhline(1.0, color=TEORIA, ls="--", lw=1)
    axs[0].set_ylabel(r"$E[N]$ simulado / teórico")
    axs[1].set_ylabel("Meia-largura do IC 95% (%)")
    axs[1].set_yscale("log")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel("Tempo de simulação T")
        ax.legend(fontsize=7.8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e5_convergencia.pdf"))
    plt.close(fig)
    return res


# ================================================================ E6: distribuição de N
def exp6_distribuicao(T=100_000, n_rep=30):
    print("E6: distribuição do número no sistema")
    lam, c, rho = 1.0, 3, 0.8
    s = rho * c / lam
    _, hists = replicar(1 / lam, s, c, T, n_rep)
    nmax = 25
    p_sim = hists[:, :nmax].mean(axis=0)
    p_ic = stats.t.ppf(0.975, n_rep - 1) * hists[:, :nmax].std(axis=0, ddof=1) / math.sqrt(n_rep)
    p_teo = pn_teorico(lam, 1 / s, c, nmax)
    pd.DataFrame(dict(n=range(nmax), p_sim=p_sim, p_ic=p_ic, p_teo=p_teo)).to_csv(
        os.path.join(DADOS, "e6_distribuicao.csv"), index=False)

    # teste qui-quadrado aproximado: compara proporções de tempo (indicativo)
    fig, ax = plt.subplots()
    n = np.arange(nmax)
    ax.bar(n, p_sim, width=0.72, color=COR[0], label="simulação", zorder=2)
    ax.plot(n, p_teo, "o", color=TEORIA, ms=3.2, label="teoria", zorder=3)
    ax.axvline(c - 0.5, color="#888888", ls=":", lw=1)
    ax.text(6.8, p_sim.max() * 0.62, "todos os servidores\nocupados ($n \\geq c$)",
            fontsize=7.3, va="top", color="#444444")
    ax.set_xlabel("Clientes no sistema ($n$)")
    ax.set_ylabel("$P(N = n)$")
    ax.legend(fontsize=8, loc="upper right")
    fig.savefig(os.path.join(FIG, "e6_distribuicao.pdf"))
    plt.close(fig)
    erro_max = np.abs(p_sim - p_teo).max()
    return dict(erro_max=erro_max, p_sim=p_sim, p_teo=p_teo)


# ================================================================ E7: trajetória
def exp7_trajetoria():
    print("E7: trajetória de N(t)")
    lam, c = 1.0, 3
    fig, axs = plt.subplots(2, 1, figsize=(4.0, 3.0), sharex=True)
    for ax, rho, cor in zip(axs, [0.5, 0.9], COR[:2]):
        s = rho * c / lam
        _, _, tr = simular(1 / lam, s, c, 200, semente=7, trace=True)
        t = np.concatenate([[0], tr[:, 0]])
        nn = np.concatenate([[0], tr[:, 1]])
        ax.step(t, nn, where="post", color=cor, lw=1.0)
        ax.axhline(c, color="#888888", ls=":", lw=1)
        ax.text(201, c, "$c$", va="center", fontsize=7.8, color="#555555")
        ax.set_ylabel("$N(t)$")
        ax.set_title(rf"$\rho$ = {rho}", fontsize=8.5, loc="left", pad=2)
    axs[1].set_xlabel("Tempo")
    axs[1].set_xlim(0, 200)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e7_trajetoria.pdf"))
    plt.close(fig)


# ================================================================ E8: warm-up, IC em duas fases e escala c=1000
def exp8_warmup_ic_escala():
    print("E8: remoção de transiente (média móvel), IC 95% em duas fases e escala c=1000")

    # --- 8a: Remoção do transiente por média móvel de replicações independentes (Raj Jain, cap. 25) ---
    media_cheg, media_atend, c = 20.0, 54.0, 3  # rho = 0.90
    teo_w = teoria_mmc(1 / media_cheg, 1 / media_atend, c)

    m_tr = 100
    T_tr = 35_000.0
    passo_tr = 50.0
    grade_t = np.arange(0.0, T_tr + passo_tr, passo_tr)
    matriz_n = np.zeros((m_tr, len(grade_t)), dtype=float)
    for r in range(m_tr):
        _, _, tr = simular(media_cheg, media_atend, c, T_tr, trace=True, T_aquec=0.0)
        t_ev = np.concatenate([[0.0], tr[:, 0]])
        n_ev = np.concatenate([[0.0], tr[:, 1]])
        idx = np.searchsorted(t_ev, grade_t, side="right") - 1
        matriz_n[r, :] = n_ev[idx]

    media_rep = matriz_n.mean(axis=0)
    t_k3, mm_k3 = media_movel_centrada(grade_t, media_rep, k=3)
    t_k25, mm_k25 = media_movel_centrada(grade_t, media_rep, k=25)

    # Identifica o joelho aproximado (curva suavizada entra na faixa estacionária ~90% de E[N])
    atingiu = np.where(mm_k25 >= 0.90 * teo_w["EN"])[0]
    t_joelho = float(t_k25[atingiu[0]]) if len(atingiu) > 0 else 8_000.0
    T_aquec_escolhido = 20_000.0

    pd.DataFrame(dict(tempo_ms=grade_t, N_medio_rep=media_rep)).to_csv(
        os.path.join(DADOS, "e8_warmup_media_movel.csv"), index=False)

    fig, ax = plt.subplots()
    ax.axvspan(0.0, T_aquec_escolhido, color="#f47230", alpha=0.10,
               label=f"Descarte ($T_{{\\mathrm{{aquec}}}} = {int(T_aquec_escolhido)}$ ms)")
    ax.plot(t_k3, mm_k3, color="#aaaaaa", lw=0.9, label="Média móvel ($k = 3$)")
    ax.plot(t_k25, mm_k25, color=COR[2], lw=1.8, label="Média móvel ($k = 25$)")
    ax.axhline(teo_w["EN"], color=TEORIA, ls="--", lw=1.0,
               label=f"$E[N]$ teór. = {teo_w['EN']:.2f}")
    ax.axvline(t_joelho, color=COR[1], ls="--", lw=1.1)
    ax.text(t_joelho + 600, teo_w["EN"] * 0.56, f"joelho $\\approx {int(t_joelho)}$ ms",
            fontsize=7.6, color="#b84a14")
    ax.set_xlabel(f"Tempo $t$ (ms) — $m = {m_tr}$ replicações")
    ax.set_ylabel("Clientes $\\bar{N}(t)$")
    ax.set_xlim(0.0, T_tr)
    ax.set_xticks([0, 7000, 15000, 20000, 28000, 35000])
    ax.set_ylim(0.0, teo_w["EN"] * 1.28)
    ax.legend(fontsize=7.2, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e8_warmup_joelho.pdf"))
    plt.close(fig)

    # Comparação quantitativa (mesma janela útil de 20.000 ms): sem descarte vs. com T_aquec = 20.000 ms
    configs_w = [
        ("Sem descarte (T_aquec = 0 ms)", 20_000.0, 0.0),
        ("Com descarte (T_aquec = 20000 ms)", 40_000.0, T_aquec_escolhido),
    ]
    linhas_w = []
    for nome, T_tot, Ta in configs_w:
        df_w, _ = replicar(media_cheg, media_atend, c, T_tot, 80, T_aquec=Ta)
        mw, hw = ic95(df_w.EW)
        mn, hn = ic95(df_w.EN)
        linhas_w.append(dict(
            config=nome, T_aquec=Ta, EW=mw, EW_ic=hw, EW_teo=teo_w["EW"],
            EN=mn, EN_ic=hn, EN_teo=teo_w["EN"],
            erro_EW_pct=100 * (mw - teo_w["EW"]) / teo_w["EW"],
            t_joelho=t_joelho,
        ))
    res_w = pd.DataFrame(linhas_w)
    res_w.to_csv(os.path.join(DADOS, "e8_warmup.csv"), index=False)

    # --- 8b: Critério de parada em duas fases para margem h_meta (Raj Jain, cap. 25) ---
    # Cenário da venda de ingressos de Vingadores: Doomsday (c = 11 workers, media_cheg = 20 ms, media_atend = 160 ms)
    mc_ic, ma_ic, c_ic = 20.0, 160.0, 11
    T_ic, Ta_ic = 130_000.0, 10_000.0
    teo_ic = teoria_mmc(1 / mc_ic, 1 / ma_ic, c_ic)
    h_meta = 2.0  # margem de erro desejada: +/- 2.0 ms em E[W] com 95% de confiança

    # Fase 1: planejar m a partir de um piloto de m_0 = 10 replicações independentes
    m_piloto = 10
    df_piloto, _ = replicar(mc_ic, ma_ic, c_ic, T_ic, m_piloto, T_aquec=Ta_ic)
    media_p = float(df_piloto.EW.mean())
    S_p = float(df_piloto.EW.std(ddof=1))
    ep_p = S_p / math.sqrt(m_piloto)
    t_p = float(stats.t.ppf(0.975, m_piloto - 1))
    h_p = t_p * ep_p
    m_plano, passos_piloto = replicacoes_necessarias(S_p, h_meta)
    pd.DataFrame(passos_piloto).to_csv(
        os.path.join(DADOS, "e8_ic_piloto_iteracoes.csv"), index=False)

    etapas_ic = [dict(
        etapa="Fase 1: Piloto",
        m=m_piloto,
        media=media_p,
        S=S_p,
        ep=ep_p,
        t_crit=t_p,
        h=h_p,
        ic_inf=media_p - h_p,
        ic_sup=media_p + h_p,
        EW_teo=teo_ic["EW"],
        contem_teo=abs(media_p - teo_ic["EW"]) <= h_p,
        atendeu_meta=h_p <= h_meta,
        proximo_m=m_plano,
    )]

    # Fase 2: estimar em lote(s) inteiramente novo(s), sem reaproveitar o piloto
    num_lote = 0
    while True:
        num_lote += 1
        df_lote, _ = replicar(mc_ic, ma_ic, c_ic, T_ic, m_plano, T_aquec=Ta_ic)
        media_l = float(df_lote.EW.mean())
        S_l = float(df_lote.EW.std(ddof=1))
        ep_l = S_l / math.sqrt(m_plano)
        t_l = float(stats.t.ppf(0.975, m_plano - 1))
        h_l = t_l * ep_l
        atendeu = h_l <= h_meta
        novo_m = m_plano if atendeu else replicacoes_necessarias(S_l, h_meta)[0]
        etapas_ic.append(dict(
            etapa=f"Fase 2: Lote novo {num_lote}",
            m=m_plano,
            media=media_l,
            S=S_l,
            ep=ep_l,
            t_crit=t_l,
            h=h_l,
            ic_inf=media_l - h_l,
            ic_sup=media_l + h_l,
            EW_teo=teo_ic["EW"],
            contem_teo=abs(media_l - teo_ic["EW"]) <= h_l,
            atendeu_meta=atendeu,
            proximo_m=novo_m,
        ))
        if atendeu:
            break
        m_plano = max(m_plano + 1, novo_m)

    res_ic = pd.DataFrame(etapas_ic)
    res_ic.to_csv(os.path.join(DADOS, "e8_ic_duas_fases.csv"), index=False)

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.65))
    pos = np.arange(len(res_ic))
    rotulos = [f"{r.etapa}\n($m = {int(r.m)}$)" for _, r in res_ic.iterrows()]

    # Painel esquerdo: IC 95% de cada etapa vs. E[W] teórico
    cores_etapa = [COR[1] if not r.atendeu_meta else COR[2] for _, r in res_ic.iterrows()]
    cores_etapa[0] = COR[0]
    for idx_r, r in res_ic.iterrows():
        axs[0].errorbar(r.media, idx_r, xerr=r.h, fmt="o", ms=4.5,
                        color=cores_etapa[idx_r], capsize=3.5, lw=1.5)
    axs[0].axvline(teo_ic["EW"], color=TEORIA, ls="--", lw=1.0,
                   label=f"$E[W]$ teór. = {teo_ic['EW']:.2f} ms")
    axs[0].set_yticks(pos)
    axs[0].set_yticklabels(rotulos, fontsize=7.8)
    axs[0].set_ylim(len(res_ic) - 0.55, -0.45)
    axs[0].set_xlabel("IC 95% para $E[W]$ (ms)")
    axs[0].legend(fontsize=7.5, loc="best")

    # Painel direito: meia-largura h obtida em cada etapa vs. h_meta
    barras = axs[1].bar(pos, res_ic.h, width=0.46, color=cores_etapa, zorder=2)
    axs[1].axhline(h_meta, color=TEORIA, ls="--", lw=1.0, zorder=3,
                   label=f"Meta $h_{{\\mathrm{{meta}}}} = {h_meta:.1f}$ ms")
    for b, (_, r) in zip(barras, res_ic.iterrows()):
        y_txt = b.get_height() * 0.72 if b.get_height() > h_meta * 1.3 else b.get_height() * 0.50
        axs[1].text(b.get_x() + b.get_width() / 2, y_txt,
                    f"$h = {r.h:.2f}$ ms\n($S = {r.S:.2f}$)",
                    ha="center", va="center", fontsize=7.4, color="white", fontweight="bold", zorder=4)
    axs[1].set_xticks(pos)
    axs[1].set_xticklabels([f"Piloto\n(m={int(res_ic.iloc[0].m)})"] +
                           [f"Lote {k}\n(m={int(res_ic.iloc[k].m)})" for k in range(1, len(res_ic))],
                           fontsize=7.8)
    axs[1].set_ylim(0, max(res_ic.h.max() * 1.28, h_meta * 1.35))
    axs[1].set_ylabel("Meia-largura $h$ (ms)")
    axs[1].legend(fontsize=7.5, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e8_ic_duas_fases.pdf"))
    plt.close(fig)

    # --- 8c: Teste de escalabilidade extrema (c = 1000 servidores) ---
    df_1k, _ = replicar(2.0, 1600.0, 1000, 100_000.0, 5, T_aquec=5_000.0)
    m_rho, h_rho = ic95(df_1k.rho)
    m_en, h_en = ic95(df_1k.EN)
    m_ew, h_ew = ic95(df_1k.EW)
    res_1k = pd.DataFrame([dict(
        c=1000, rho=m_rho, rho_ic=h_rho, rho_teo=0.8,
        EN=m_en, EN_ic=h_en, EN_teo=800.0,
        EW=m_ew, EW_ic=h_ew, EW_teo=1600.0,
        little_max=df_1k.erro_little.abs().max(),
    )])
    res_1k.to_csv(os.path.join(DADOS, "e8_escala_1000.csv"), index=False)
    return res_w, res_ic, res_1k


def gerar_figuras_2col():
    """Gera variantes 2x1 verticais em figuras_2col/ para o layout em duas colunas."""
    res = pd.read_csv(os.path.join(DADOS, "e3_escala.csv"))
    fig, axs = plt.subplots(2, 1, figsize=(3.9, 3.85), sharex=True)
    ordem = ["4 filas M/M/1 separadas", "M/M/4 fila única", "M/M/1 rápido"]
    for i, nome in enumerate(ordem):
        d = res[res.config == nome]
        for ax, met in zip(axs, ["EW", "EWq"]):
            ax.plot(d.rho, d[met + "_teo"], color=COR[i], label=nome)
            ax.errorbar(d.rho, d[met], yerr=d[met + "_ic"], fmt="o", ms=3.2, color=COR[i], capsize=2, lw=1)
    axs[0].set_ylabel("Tempo no sistema $E[W]$")
    axs[1].set_ylabel("Tempo na fila $E[W_q]$")
    axs[1].set_xlabel(r"Ocupação por servidor ($\rho$)")
    for ax in axs:
        ax.set_yscale("log")
    axs[0].legend(fontsize=7.6, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG2, "e3_escala.pdf"))
    plt.close(fig)

    res = pd.read_csv(os.path.join(DADOS, "e4_dimensionamento.csv"))
    fig, axs = plt.subplots(2, 1, figsize=(3.9, 3.75), sharex=True)
    axs[0].plot(res.c, res.EWq_teo, color=COR[0], label="teoria")
    axs[0].errorbar(res.c, res.EWq, yerr=res.EWq_ic, fmt="o", ms=3.5, color=COR[0], capsize=2, lw=1, label="simulação")
    axs[0].axhline(20.0, color=TEORIA, ls="--", lw=1)
    axs[0].text(14.9, 13.5, "meta SLA: 20 ms", ha="right", va="top", fontsize=7.5)
    axs[0].set_yscale("log")
    axs[0].set_ylabel("Espera na fila (ms)")
    axs[0].legend(fontsize=7.6, loc="upper right")
    axs[1].plot(res.c, 100 * res.rho_teo, color=COR[1], label="ocupação")
    axs[1].plot(res.c, 100 * res.Pespera_teo, color=COR[2], label="P(esperar)")
    axs[1].errorbar(res.c, 100 * res.rho, yerr=100 * res.rho_ic, fmt="o", ms=3.5, color=COR[1], capsize=2, lw=1)
    axs[1].errorbar(res.c, 100 * res.Pespera, yerr=100 * res.Pespera_ic, fmt="o", ms=3.5, color=COR[2], capsize=2, lw=1)
    axs[1].set_ylabel("Porcentagem (%)")
    axs[1].set_xlabel("Número de workers ($c$)")
    axs[1].set_xticks(range(9, 16))
    axs[1].legend(fontsize=7.6, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG2, "e4_dimensionamento.pdf"))
    plt.close(fig)

    res = pd.read_csv(os.path.join(DADOS, "e5_convergencia.csv"))
    fig, axs = plt.subplots(2, 1, figsize=(3.9, 3.75), sharex=True)
    for i, rho in enumerate([0.5, 0.9]):
        d = res[res.rho == rho]
        axs[0].errorbar(d["T"], d.EN / d.EN_teo, yerr=d.EN_ic / d.EN_teo, fmt="o-", ms=3.5, color=COR[i], capsize=2, lw=1.2, label=rf"$\rho$ = {rho}")
        axs[1].plot(d["T"], d.ic_rel, "o-", ms=3.5, color=COR[i], label=rf"$\rho$ = {rho}")
    axs[0].axhline(1.0, color=TEORIA, ls="--", lw=1)
    axs[0].set_ylabel(r"$E[N]$ sim. / teórico")
    axs[1].set_ylabel("Meia-largura IC (%)")
    axs[1].set_yscale("log")
    axs[1].set_xscale("log")
    axs[1].set_xlabel("Tempo de simulação $T$")
    axs[0].legend(fontsize=7.6, loc="lower right")
    axs[1].legend(fontsize=7.6, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG2, "e5_convergencia.pdf"))
    plt.close(fig)

    res_ic = pd.read_csv(os.path.join(DADOS, "e8_ic_duas_fases.csv"))
    teo_ic = teoria_mmc(1 / 20.0, 1 / 160.0, 11)
    h_meta = 2.0
    fig, axs = plt.subplots(2, 1, figsize=(3.9, 3.85))
    pos = np.arange(len(res_ic))
    rotulos = [f"Piloto\n($m = {int(res_ic.iloc[0].m)}$)"] + [f"Lote {k}\n($m = {int(res_ic.iloc[k].m)}$)" for k in range(1, len(res_ic))]
    if len(res_ic) == 2:
        rotulos[1] = f"Lote novo\n($m = {int(res_ic.iloc[1].m)}$)"
    cores_etapa = [COR[1] if not r.atendeu_meta else COR[2] for _, r in res_ic.iterrows()]
    cores_etapa[0] = COR[0]
    for idx_r, r in res_ic.iterrows():
        axs[0].errorbar(r.media, idx_r, xerr=r.h, fmt="o", ms=4.5, color=cores_etapa[idx_r], capsize=3.5, lw=1.5)
    axs[0].axvline(teo_ic["EW"], color=TEORIA, ls="--", lw=1.0, label=f"$E[W]$ teór. = {teo_ic['EW']:.2f} ms")
    axs[0].set_yticks(pos)
    axs[0].set_yticklabels(rotulos, fontsize=7.8)
    axs[0].set_ylim(len(res_ic) - 0.50, -0.50)
    axs[0].set_xlabel("IC 95% para $E[W]$ (ms)")
    axs[0].legend(fontsize=7.5, loc="upper right")
    barras = axs[1].bar(pos, res_ic.h, width=0.42, color=cores_etapa, zorder=2)
    axs[1].axhline(h_meta, color=TEORIA, ls="--", lw=1.0, zorder=3, label=f"Meta $h_{{\\mathrm{{meta}}}} = {h_meta:.1f}$ ms")
    for b, (_, r) in zip(barras, res_ic.iterrows()):
        y_txt = b.get_height() * 0.72 if b.get_height() > h_meta * 1.3 else b.get_height() * 0.50
        axs[1].text(b.get_x() + b.get_width() / 2, y_txt, f"$h = {r.h:.2f}$ ms\n($S = {r.S:.2f}$)",
                    ha="center", va="center", fontsize=7.3, color="white", fontweight="bold", zorder=4)
    axs[1].set_xticks(pos)
    axs[1].set_xticklabels([r.replace("\n", " ") for r in rotulos], fontsize=7.8)
    axs[1].set_ylim(0, max(res_ic.h.max() * 1.25, h_meta * 1.35))
    axs[1].set_ylabel("Meia-largura $h$ (ms)")
    axs[1].legend(fontsize=7.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG2, "e8_ic_duas_fases.pdf"))
    plt.close(fig)


if __name__ == "__main__":
    e1 = exp1_validacao()
    e2 = exp2_rho()
    e3 = exp3_escala()
    e4 = exp4_dimensionamento()
    e5 = exp5_convergencia()
    e6 = exp6_distribuicao()
    exp7_trajetoria()
    e8_w, e8_ic, e8_1k = exp8_warmup_ic_escala()
    gerar_figuras_2col()
    print("\nResumo E6: maior diferença |P_sim - P_teo| =", round(e6["erro_max"], 5))
    ult = e8_ic.iloc[-1]
    print("Resumo E8 (IC duas fases): etapas =", len(e8_ic),
          "| m final =", int(ult["m"]),
          "| IC 95% =", f"{ult['media']:.2f} +/- {ult['h']:.2f} ms")
    print("Resumo E8 (c=1000): rho =", round(e8_1k.iloc[0]["rho"], 5),
          "EN =", round(e8_1k.iloc[0]["EN"], 2),
          "little_max =", e8_1k.iloc[0]["little_max"])
    print("Pronto. Figuras em figuras/ e tabelas em dados/.")
