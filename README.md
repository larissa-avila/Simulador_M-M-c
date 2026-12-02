# Simulador de Fila M/M/c

Simulação por eventos discretos de um sistema de filas **M/M/c**, escrita em C. O código foi adaptado a partir de um simulador M/M/1 desenvolvido em sala de aula na disciplina de Teoria das Filas (UNIFENAS).

## O que é uma fila M/M/c

Na notação de Kendall:

- **M**: o tempo entre chegadas segue uma distribuição exponencial (processo de Poisson);
- **M**: o tempo de atendimento também é exponencial;
- **c**: há `c` servidores atendendo em paralelo, com uma fila única.

Quando o cliente chega e há algum servidor livre, ele é atendido na hora. Se todos estiverem ocupados, ele espera na fila até alguém liberar.

## Como compilar

O programa usa a biblioteca matemática, então é preciso passar `-lm` no final:

```bash
gcc mmc.c -o mmc -lm
```

## Como executar

```bash
./mmc
```

O programa pede quatro valores:

| Entrada | Descrição | Exemplo |
|---|---|---|
| Tempo médio entre chegadas | Intervalo médio entre um cliente e outro (1/λ) | `1` |
| Tempo médio dos atendimentos | Duração média de um atendimento em cada servidor (1/μ) | `2.7` |
| Quantidade de servidores (c) | Número de servidores em paralelo | `3` |
| Tempo total de simulação | Até quando a simulação roda | `100000` |

Também dá pra passar as entradas direto pelo terminal, sem digitar uma por uma:

```bash
printf "1\n2.7\n3\n100000\n" | ./mmc | tail -4
```

> **Atenção:** a ocupação ρ = λ / (c·μ) precisa ser **menor que 1**. Se for igual ou maior, chegam mais clientes do que os servidores conseguem atender, a fila cresce sem parar e os resultados perdem o sentido.

## Saída

Durante a execução, o programa mostra cada evento (chegada ou saída), o horário em que ele aconteceu e quantas pessoas há no sistema. No final, imprime:

- **ocupação**: fração média do tempo em que cada servidor fica ocupado;
- **E[N]**: número médio de clientes no sistema (esperando + sendo atendidos);
- **E[W]**: tempo médio que cada cliente passa no sistema;
- **Erro de Little**: diferença entre E[N] e λ·E[W]. Pela Lei de Little, deve ficar próximo de zero.

## Como funciona

A simulação não avança o tempo em passos fixos. Ela **pula de um evento para o próximo**:

1. Cada servidor tem um horário de saída guardado num vetor. Um servidor livre tem saída igual a `INFINITY`.
2. A cada iteração, o próximo evento é o menor entre a próxima chegada e a saída mais próxima.
3. **Na chegada:** se houver menos de `c` pessoas no sistema, um servidor livre começa o atendimento; se não, o cliente espera. A próxima chegada é agendada em seguida.
4. **Na saída:** se ainda houver `c` ou mais pessoas no sistema, alguém estava esperando e o servidor que liberou já atende essa pessoa. Se não, o servidor fica livre.

Os tempos exponenciais são gerados pelo método da transformada inversa: `t = −média · ln(U)`, com `U` sorteado no intervalo (0, 1].

E[N] e E[W] são calculados pelo **método das áreas**. E[N] é a área debaixo do gráfico "clientes no sistema × tempo", dividida pelo tempo total. E[W] é a área entre as curvas de chegadas acumuladas e saídas acumuladas, dividida pelo número de clientes.

## Mudanças em relação ao M/M/1

| M/M/1 | M/M/c |
|---|---|
| Uma variável `saida_cliente` | Vetor `saida_cliente[c]`, alocado com `malloc` |
| Servidor livre identificado por `fila == 0` | Servidor livre identificado por `saida_cliente[i] == INFINITY` |
| Atende na chegada se `fila == 0` | Atende na chegada se `fila < c` |
| Atende o próximo na saída se `fila > 0` | Atende o próximo na saída se `fila >= c` |
| Ocupação = trabalho / tempo | Ocupação = trabalho / (tempo × c) |

Também foram adicionadas duas funções auxiliares: `proximo_servidor()`, que encontra o servidor que termina primeiro, e `servidor_livre()`, que encontra um servidor ocioso.

## Validação

Os resultados foram comparados com os valores teóricos do modelo M/M/c (fórmula de Erlang C), com tempo de simulação de 200.000:

| c | Chegadas | Atendimento | Ocupação (sim. / teór.) | E[N] (sim. / teór.) |
|---|---|---|---|---|
| 1 | 1 | 0,8 | 0,800 / 0,800 | 4,00 / 4,00 |
| 2 | 1 | 1,8 | 0,897 / 0,900 | 9,63 / 9,47 |
| 3 | 1 | 2,7 | 0,902 / 0,900 | 10,31 / 10,05 |

Em todos os casos, o erro de Little ficou em zero. Com ocupação alta (90%), E[N] varia bastante de uma rodada para outra, então diferenças pequenas em relação à teoria são esperadas.

## Dicas

- Para repetir exatamente a mesma simulação, troque a semente `time(NULL)` pela linha comentada `int sementeAleat = 10;`.
- Para acompanhar a simulação evento por evento, descomente o `getchar();` no final do laço e use um tempo de simulação pequeno, como `10`.
- Com `c = 1`, o programa se comporta como o simulador M/M/1 original.

## Versão experimental e artigo

Além do `mmc.c`, o projeto tem:

- `simulador/mmc_exp.c`: mesma lógica do `mmc.c`, mas recebe os parâmetros pela linha de comando, não imprime cada evento, suporta período de aquecimento (`tempo_aquecimento`) e acumula a ocupação de forma exata no intervalo `[T_aquec, T]`. Também calcula métricas extras (E[Nq], E[Wq], probabilidade de espera, número máximo no sistema e distribuição de N):

  ```bash
  # Linux / macOS:
  gcc -O2 -o simulador/mmc_exp simulador/mmc_exp.c -lm
  ./simulador/mmc_exp 1 2.7 3 100000 42 5000
  # Windows (PowerShell / MinGW):
  gcc -O2 -o simulador/mmc_exp.exe simulador/mmc_exp.c -lm
  .\simulador\mmc_exp.exe 1 2.7 3 100000 42 5000
  # argumentos: tempo_medio_chegadas tempo_medio_atendimento c tempo_simulacao semente [tempo_aquecimento] [trace]
  ```

- `experimentos/experimentos.py`: roda todos os cenários do artigo (precisa de `numpy`, `scipy`, `pandas` e `matplotlib`), detectando automaticamente `.exe` no Windows, e salva as tabelas em `dados/` e os gráficos em `figuras/`:

  ```bash
  python experimentos/experimentos.py
  ```

  Além da trajetória temporal inicial (Seção 4.1), da validação contra Erlang C (`E1`), da variação de ocupação (`E2`), da economia de escala (`E3`), da convergência (`E5`) e da distribuição de `N` (`E6`), o script inclui:
  - **E4 (Cenário computacional):** dimensionamento de *workers* na bilheteria on-line de uma rede de cinemas na estreia de *Vingadores: Doomsday*, com pedidos a cada 20 ms, reserva + pagamento médio de 160 ms e SLA de fila de 20 ms;
  - **E7 (Remoção do transiente e IC em duas fases — Raj Jain, cap. 25):**
    - diagnóstico visual do transiente por média móvel entre replicações independentes (identificação do joelho da curva e corte com folga em `figuras/e8_warmup_joelho.pdf`) e validação do descarte sob alta carga (`dados/e8_warmup.csv`);
    - critério de parada em **duas fases** pelo IC 95% (*t* de Student com $m-1$ graus de liberdade): piloto de $m_0 = 10$ replicações para planejar $m$ por ponto fixo (`dados/e8_ic_piloto_iteracoes.csv`) seguido de estimativa em lote inteiramente novo com sementes inéditas até atingir $h \le 2{,}0\text{ ms}$ (`dados/e8_ic_duas_fases.csv` e `figuras/e8_ic_duas_fases.pdf`);
  - **E8 (Escalabilidade extrema):** teste com `c = 1000` servidores sob ocupação de 80% (`dados/e8_escala_1000.csv`).

- `artigo/artigo.tex` e `artigo/artigo_duas_colunas.tex`: o artigo em LaTeX (versão em coluna única e versão alternativa em **duas colunas** conforme especificação da disciplina) com a fundamentação (incluindo remoção de transiente por média móvel, graus de liberdade e intervalos de confiança em duas fases com *t* de Student) e os resultados dos experimentos.
