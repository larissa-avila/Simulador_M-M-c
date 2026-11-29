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
DADOS = os.path.join(RAIZ, "dados")
os.makedirs(FIG, exist_ok=True)
os.makedirs(DADOS, exist_ok=True)

COLUNAS = ["rho", "EN", "EW", "ENq", "EWq", "Pespera", "lambda_obs",
           "erro_little", "chegadas", "maxN"]

# ---------------------------------------------------------------- estilo
COR = ["#257de0", "#f47230", "#00b894"]   # azul, laranja, verde-água
TEORIA = "#333333"
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#dddddd",
    "grid.linewidth": 0.6,
    "lines.linewidth": 1.8,
    "legend.frameon": False,
    "figure.figsize": (6.0, 3.6),
    "savefig.bbox": "tight",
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
        ax.errorbar(d.rho, d.EW_norm, yerr=d.EW_ic / d.s, fmt="o", ms=4,
                    color=COR[i], capsize=2, lw=1)
    ax.set_xlabel(r"Ocupação por servidor ($\rho$)")
    ax.set_ylabel(r"$E[W]\,/\,E[S]$")
    ax.set_yscale("log")
    ax.legend(title="Linhas: teoria | pontos: simulação (IC 95%)", title_fontsize=8, fontsize=9)
    fig.savefig(os.path.join(FIG, "e2_ew_rho.pdf"))
    plt.close(fig)

    # Figura: P(espera) x rho
    fig, ax = plt.subplots()
    for i, c in enumerate([1, 2, 4]):
        d = res[res.c == c]
        ax.plot(d.rho, d.Pespera_teo, color=COR[i], label=f"c = {c}")
        ax.errorbar(d.rho, d.Pespera, yerr=d.Pespera_ic, fmt="o", ms=4,
                    color=COR[i], capsize=2, lw=1)
    ax.set_xlabel(r"Ocupação por servidor ($\rho$)")
    ax.set_ylabel("Probabilidade de esperar")
    ax.legend(title="Linhas: teoria | pontos: simulação", title_fontsize=8, fontsize=9)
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

    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4), sharex=True)
    ordem = ["4 filas M/M/1 separadas", "M/M/4 fila única", "M/M/1 rápido"]
    for i, nome in enumerate(ordem):
        d = res[res.config == nome]
        for ax, met in zip(axs, ["EW", "EWq"]):
            ax.plot(d.rho, d[met + "_teo"], color=COR[i], label=nome)
            ax.errorbar(d.rho, d[met], yerr=d[met + "_ic"], fmt="o", ms=3.5,
                        color=COR[i], capsize=2, lw=1)
    axs[0].set_ylabel("Tempo médio no sistema $E[W]$")
    axs[1].set_ylabel("Tempo médio na fila $E[W_q]$")
    for ax in axs:
        ax.set_xlabel(r"Ocupação ($\rho$)")
        ax.set_yscale("log")
    axs[0].legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e3_escala.pdf"))
    plt.close(fig)
    return res


# ================================================================ E4: dimensionamento (API de Checkout - Black Friday)
def exp4_dimensionamento(T=2_000_000, n_rep=20):
    print("E4: dimensionamento (cluster API de Checkout, Black Friday)")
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

    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
    axs[0].plot(res.c, res.EWq_teo, color=COR[0], label="teoria")
    axs[0].errorbar(res.c, res.EWq, yerr=res.EWq_ic, fmt="o", ms=4, color=COR[0],
                    capsize=2, lw=1, label="simulação")
    axs[0].axhline(20.0, color=TEORIA, ls="--", lw=1)
    axs[0].text(14.9, 22.0, "meta SLA: 20 ms", ha="right", fontsize=8)
    axs[0].set_yscale("log")
    axs[0].set_ylabel("Espera média na fila (ms)")
    axs[1].plot(res.c, 100 * res.rho_teo, color=COR[1], label="ocupação")
    axs[1].plot(res.c, 100 * res.Pespera_teo, color=COR[2], label="P(esperar)")
    axs[1].errorbar(res.c, 100 * res.rho, yerr=100 * res.rho_ic, fmt="o", ms=4,
                    color=COR[1], capsize=2, lw=1)
    axs[1].errorbar(res.c, 100 * res.Pespera, yerr=100 * res.Pespera_ic, fmt="o", ms=4,
                    color=COR[2], capsize=2, lw=1)
    axs[1].set_ylabel("%")
    axs[1].legend(fontsize=8)
    axs[0].legend(fontsize=8)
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

    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for i, rho in enumerate([0.5, 0.9]):
        d = res[res.rho == rho]
        axs[0].errorbar(d["T"], d.EN / d.EN_teo, yerr=d.EN_ic / d.EN_teo, fmt="o-",
                        ms=4, color=COR[i], capsize=2, lw=1.2, label=rf"$\rho$ = {rho}")
        axs[1].plot(d["T"], d.ic_rel, "o-", ms=4, color=COR[i], label=rf"$\rho$ = {rho}")
    axs[0].axhline(1.0, color=TEORIA, ls="--", lw=1)
    axs[0].set_ylabel(r"$E[N]$ simulado / teórico")
    axs[1].set_ylabel("Meia-largura do IC 95% (% do teórico)")
    axs[1].set_yscale("log")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel("Tempo de simulação T")
        ax.legend(fontsize=8)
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
    ax.bar(n, p_sim, width=0.7, color=COR[0], label="simulação", zorder=2)
    ax.plot(n, p_teo, "o", color=TEORIA, ms=4, label="teoria", zorder=3)
    ax.axvline(c - 0.5, color="#999999", ls=":", lw=1)
    ax.text(c + 1.5, p_sim.max() * 0.97, "à direita da linha pontilhada,\ntodos os servidores estão ocupados", fontsize=8, va="top")
    ax.set_xlabel("Número de clientes no sistema (n)")
    ax.set_ylabel("P(N = n)")
    ax.legend(fontsize=9)
    fig.savefig(os.path.join(FIG, "e6_distribuicao.pdf"))
    plt.close(fig)
    erro_max = np.abs(p_sim - p_teo).max()
    return dict(erro_max=erro_max, p_sim=p_sim, p_teo=p_teo)


# ================================================================ E7: trajetória
def exp7_trajetoria():
    print("E7: trajetória de N(t)")
    lam, c = 1.0, 3
    fig, axs = plt.subplots(2, 1, figsize=(6.4, 4.2), sharex=True)
    for ax, rho, cor in zip(axs, [0.5, 0.9], COR[:2]):
        s = rho * c / lam
        _, _, tr = simular(1 / lam, s, c, 200, semente=7, trace=True)
        t = np.concatenate([[0], tr[:, 0]])
        nn = np.concatenate([[0], tr[:, 1]])
        ax.step(t, nn, where="post", color=cor, lw=1.2)
        ax.axhline(c, color="#999999", ls=":", lw=1)
        ax.text(201, c, "c", va="center", fontsize=8, color="#666666")
        ax.set_ylabel("N(t)")
        ax.set_title(rf"$\rho$ = {rho}", fontsize=9, loc="left")
    axs[1].set_xlabel("Tempo")
    axs[1].set_xlim(0, 200)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e7_trajetoria.pdf"))
    plt.close(fig)


# ================================================================ E8: warm-up, IC iterativo e escala c=1000
def exp8_warmup_ic_escala():
    print("E8: warm-up, dimensionamento iterativo de n (IC 95%) e escala c=1000")

    # --- 8a: Efeito do período de aquecimento (warm-up) ---
    media_cheg, media_atend, c = 20.0, 54.0, 3  # rho = 0.90
    teo_w = teoria_mmc(1 / media_cheg, 1 / media_atend, c)
    configs_w = [
        ("Sem descarte (T_aquec = 0 ms)", 20_000.0, 0.0),
        ("Com descarte (T_aquec = 4000 ms)", 24_000.0, 4_000.0),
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
        ))
    res_w = pd.DataFrame(linhas_w)
    res_w.to_csv(os.path.join(DADOS, "e8_warmup.csv"), index=False)

    # --- 8b: Dimensionamento iterativo de n para margem de erro alvo h ---
    # Cenário da API de Checkout (c = 11 workers, media_cheg = 20 ms, media_atend = 160 ms)
    mc_ic, ma_ic, c_ic = 20.0, 160.0, 11
    teo_ic = teoria_mmc(1 / mc_ic, 1 / ma_ic, c_ic)
    h_alvo = 2.0  # margem de erro desejada: +/- 2.0 ms em E[W]
    amostras = []
    linhas_ic = []
    for n in range(1, 201):
        m, _, _ = simular(mc_ic, ma_ic, c_ic, 120_000.0, T_aquec=4_000.0)
        amostras.append(m["EW"])
        if n >= 5:
            arr = np.array(amostras)
            media = arr.mean()
            dp = arr.std(ddof=1)
            ep = dp / math.sqrt(n)
            t_crit = stats.t.ppf(0.975, n - 1)
            h = t_crit * ep
            linhas_ic.append(dict(n=n, media=media, dp=dp, ep=ep, t_crit=t_crit,
                                  h=h, EW_teo=teo_ic["EW"]))
            if h <= h_alvo and n >= 10:
                break
    res_ic = pd.DataFrame(linhas_ic)
    res_ic.to_csv(os.path.join(DADOS, "e8_ic_iterativo.csv"), index=False)

    fig, ax = plt.subplots()
    ax.plot(res_ic.n, res_ic.h, color=COR[0], label="Meia-largura $h$ (IC 95%, t-Student)")
    ax.axhline(h_alvo, color=TEORIA, ls="--", lw=1, label=rf"Margem alvo $h_{{\text{{alvo}}}} = {h_alvo:.1f}$ ms")
    ax.set_xlabel("Número de replicações ($n$)")
    ax.set_ylabel("Meia-largura do IC 95% para $E[W]$ (ms)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e8_ic_iterativo.pdf"))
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


if __name__ == "__main__":
    e1 = exp1_validacao()
    e2 = exp2_rho()
    e3 = exp3_escala()
    e4 = exp4_dimensionamento()
    e5 = exp5_convergencia()
    e6 = exp6_distribuicao()
    exp7_trajetoria()
    e8_w, e8_ic, e8_1k = exp8_warmup_ic_escala()
    print("\nResumo E6: maior diferença |P_sim - P_teo| =", round(e6["erro_max"], 5))
    print("Resumo E8 (IC iterativo): n final =", int(e8_ic.iloc[-1]["n"]),
          "h =", round(e8_ic.iloc[-1]["h"], 3), "ms")
    print("Resumo E8 (c=1000): rho =", round(e8_1k.iloc[0]["rho"], 5),
          "EN =", round(e8_1k.iloc[0]["EN"], 2),
          "little_max =", e8_1k.iloc[0]["little_max"])
    print("Pronto. Figuras em figuras/ e tabelas em dados/.")
