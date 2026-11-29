/**
 * mmc_exp.c
 * Versão "experimental" do simulador M/M/c (mmc.c).
 *
 * A lógica da simulação é a mesma do mmc.c. As diferenças são:
 *  - os parâmetros vêm da linha de comando (pra poder rodar em lote pelo Python);
 *  - não imprime cada evento (deixa a execução muito mais rápida);
 *  - calcula métricas extras: E[Nq], E[Wq], probabilidade de esperar,
 *    número máximo no sistema e a distribuição de N (P(n)).
 *
 * Uso:
 *   ./mmc_exp <tempo_medio_chegadas> <tempo_medio_atendimento> <c> <tempo_simulacao> <semente>
 *
 * Saída (2 linhas):
 *   linha 1: métricas separadas por vírgula (veja o printf no final)
 *   linha 2: "hist," seguido de P(0), P(1), ..., P(HMAX-1), P(>=HMAX)
 */

#include<stdio.h>
#include<stdlib.h>
#include<math.h>

#define HMAX 60   // tamanho do histograma de N

typedef struct Info_{
	unsigned long int numero_eventos;
	double soma_areas;
	double tempo_anterior;
} Info;

void iniciaInfo(Info *info){
	info->numero_eventos = 0;
	info->soma_areas = 0.0;
	info->tempo_anterior = 0.0;
}

//retorna um numero pseudo-aleatório entre (0,1]
double aleatorio() {
	double u = rand() / ((double) RAND_MAX + 1);
	u = 1.0 - u;
	return (u);
}

double min(double n1, double n2){
	if(n1 < n2) return n1;
	return n2;
}

int proximo_servidor(double *saida_cliente, int c){
	int i, menor = 0;
	for(i = 1; i < c; i++){
		if(saida_cliente[i] < saida_cliente[menor]) menor = i;
	}
	return menor;
}

int servidor_livre(double *saida_cliente, int c){
	int i;
	for(i = 0; i < c; i++){
		if(saida_cliente[i] == INFINITY) return i;
	}
	return -1;
}

int main(int argc, char *argv[]) {

	if(argc < 6){
		fprintf(stderr, "uso: %s media_chegadas media_atendimento c tempo_simulacao semente\n", argv[0]);
		return 1;
	}

	double intervalo_chegadas = 1.0 / atof(argv[1]);   // vira a taxa lambda
	double media_atendimento  = 1.0 / atof(argv[2]);   // vira a taxa mu
	int c                     = atoi(argv[3]);
	double tempo_simulacao    = atof(argv[4]);
	srand((unsigned) atoi(argv[5]));
	int trace = (argc > 6);  // 6º argumento opcional: imprime "tempo,N" de cada evento em stderr

	Info en, ew_chegadas, ew_saidas;
	iniciaInfo(&en);
	iniciaInfo(&ew_chegadas);
	iniciaInfo(&ew_saidas);

	double tempo_decorrido = 0.0;
	double chegada_cliente = (-1.0/intervalo_chegadas) * log(aleatorio());
	unsigned long int fila = 0;

	double *saida_cliente = (double *) malloc(c * sizeof(double));
	int i;
	for(i = 0; i < c; i++) saida_cliente[i] = INFINITY;

	double soma_atendimentos = 0.0;

	/* métricas extras */
	double area_nq = 0.0;                 // área debaixo de Nq(t) = max(N - c, 0)
	unsigned long int chegadas_esperaram = 0; // chegadas que encontraram todos ocupados
	unsigned long int max_sistema = 0;    // maior N observado
	double hist[HMAX + 1];                // tempo passado com N = n
	for(i = 0; i <= HMAX; i++) hist[i] = 0.0;
	double tempo_ultimo_evento = 0.0;

	while(tempo_decorrido < tempo_simulacao){
		int s = proximo_servidor(saida_cliente, c);
		tempo_decorrido = min(chegada_cliente, saida_cliente[s]);

		/* antes de mudar N: acumula o trecho em que N ficou constante */
		double dt = tempo_decorrido - tempo_ultimo_evento;
		if(fila > (unsigned long) c) area_nq += (fila - c) * dt;
		hist[fila < HMAX ? fila : HMAX] += dt;
		tempo_ultimo_evento = tempo_decorrido;

		if(tempo_decorrido == chegada_cliente){
			if(fila < (unsigned long) c){
				int livre = servidor_livre(saida_cliente, c);
				saida_cliente[livre] = tempo_decorrido +
					(-1.0/media_atendimento) * log(aleatorio());
				soma_atendimentos += saida_cliente[livre] - tempo_decorrido;
			}else{
				chegadas_esperaram++;
			}
			fila++;
			if(fila > max_sistema) max_sistema = fila;

			chegada_cliente = tempo_decorrido +
				(-1.0/intervalo_chegadas) * log(aleatorio());

			en.soma_areas += en.numero_eventos * (tempo_decorrido - en.tempo_anterior);
			en.tempo_anterior = tempo_decorrido;
			en.numero_eventos++;

			ew_chegadas.soma_areas += ew_chegadas.numero_eventos * (tempo_decorrido - ew_chegadas.tempo_anterior);
			ew_chegadas.tempo_anterior = tempo_decorrido;
			ew_chegadas.numero_eventos++;
		}else{
			fila--;
			if(fila >= (unsigned long) c){
				saida_cliente[s] = tempo_decorrido +
					(-1.0/media_atendimento) * log(aleatorio());
				soma_atendimentos += saida_cliente[s] - tempo_decorrido;
			}else{
				saida_cliente[s] = INFINITY;
			}

			en.soma_areas += en.numero_eventos * (tempo_decorrido - en.tempo_anterior);
			en.tempo_anterior = tempo_decorrido;
			en.numero_eventos--;

			ew_saidas.soma_areas += ew_saidas.numero_eventos * (tempo_decorrido - ew_saidas.tempo_anterior);
			ew_saidas.tempo_anterior = tempo_decorrido;
			ew_saidas.numero_eventos++;
		}
		if(trace) fprintf(stderr, "%.6f,%lu\n", tempo_decorrido, fila);
	}
	ew_chegadas.soma_areas += ew_chegadas.numero_eventos * (tempo_decorrido - ew_chegadas.tempo_anterior);
	ew_saidas.soma_areas += ew_saidas.numero_eventos * (tempo_decorrido - ew_saidas.tempo_anterior);

	double chegadas = (double) ew_chegadas.numero_eventos;
	double lambda   = chegadas / tempo_decorrido;
	double ocupacao = soma_atendimentos / (tempo_decorrido * c);
	double en_final = en.soma_areas / tempo_decorrido;
	double ew_final = (ew_chegadas.soma_areas - ew_saidas.soma_areas) / chegadas;
	double enq      = area_nq / tempo_decorrido;
	double ewq      = area_nq / chegadas;
	double p_espera = chegadas_esperaram / chegadas;
	double little   = en_final - lambda * ew_final;

	/* ocupacao, E[N], E[W], E[Nq], E[Wq], P(espera), lambda_obs, erro_little, chegadas, max_N */
	printf("%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.10f,%.0f,%lu\n",
		ocupacao, en_final, ew_final, enq, ewq, p_espera, lambda, little, chegadas, max_sistema);

	printf("hist");
	for(i = 0; i <= HMAX; i++) printf(",%.8f", hist[i] / tempo_decorrido);
	printf("\n");

	free(saida_cliente);
	return 0;
}
