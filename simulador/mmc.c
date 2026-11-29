
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<time.h>

typedef struct Info_{
	unsigned long int numero_eventos;//fila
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
	u = 1.0 - u; // limitando entre (0,1]
	return (u);
}

double min(double n1, double n2){
	if(n1 < n2) return n1;
	return n2;
}

/**
 * NOVO (M/M/c): procura, entre os c servidores, aquele que vai
 * terminar o atendimento primeiro (menor tempo de saída).
 * Servidor ocioso tem saída = INFINITY, então nunca é escolhido.
 */
int proximo_servidor(double *saida_cliente, int c){
	int i, menor = 0;
	for(i = 1; i < c; i++){
		if(saida_cliente[i] < saida_cliente[menor]) menor = i;
	}
	return menor;
}

/**
 * NOVO (M/M/c): procura um servidor livre (saída = INFINITY).
 * Retorna -1 se todos estiverem ocupados.
 */
int servidor_livre(double *saida_cliente, int c){
	int i;
	for(i = 0; i < c; i++){
		if(saida_cliente[i] == INFINITY) return i;
	}
	return -1;
}

int main() {

	Info en;
	Info ew_chegadas;
	Info ew_saidas;

	iniciaInfo(&en);
	iniciaInfo(&ew_chegadas);
	iniciaInfo(&ew_saidas);

	//semente aleatória
	int sementeAleat = time(NULL);
	//int sementeAleat = 10;
	srand(sementeAleat); // inicia a função de geração de números pseudo-aleatórios

	/**
	 * tempo médio entre chegadas
	 * tempo médio de atendimento
	 */
	double intervalo_chegadas;
	printf("Informe o tempo médio entre chegadas: ");
	scanf("%lF", &intervalo_chegadas);
	intervalo_chegadas = 1.0/intervalo_chegadas;

	double media_atendimento;
	printf("Informe o tempo médio dos atendimentos: ");
	scanf("%lF", &media_atendimento);
	media_atendimento = 1.0/media_atendimento;

	/**
	 * NOVO (M/M/c): quantidade de servidores
	 */
	int c;
	printf("Informe a quantidade de servidores (c): ");
	scanf("%d", &c);

	/**
	 * por quanto tempo esta simulação executa?
	 */

	double tempo_simulacao;
	printf("Informe o tempo total de simulação: ");
	scanf("%lF", &tempo_simulacao);

	/**
	 * em que tempo estamos?
	 */
	double tempo_decorrido = 0.0;

	/**
	 * chegada do próximo "cliente"
	 */
	double chegada_cliente = (-1.0/intervalo_chegadas) * log(aleatorio());

	/**
	 * fila para "guardar" os clientes
	 * (conta TODOS no sistema: os em atendimento + os esperando)
	 */
	unsigned long int fila = 0;

	/**
	 * NOVO (M/M/c): agora é um VETOR, um tempo de saída por servidor.
	 * INFINITY significa "servidor ocioso".
	 */
	double *saida_cliente = (double *) malloc(c * sizeof(double));
	int i;
	for(i = 0; i < c; i++) saida_cliente[i] = INFINITY;

	/**
	 * medidas de interesse
	 */
	double soma_atendimentos = 0.0;//ocupação

	/**
	 * "coração da simulação"
	 */
	while(tempo_decorrido < tempo_simulacao){
		//qual servidor termina primeiro?
		int s = proximo_servidor(saida_cliente, c);

		//próximo evento: chegada ou a saída mais próxima
		//(se ninguém está sendo atendido, a saída é INFINITY e a chegada vence)
		tempo_decorrido = min(chegada_cliente, saida_cliente[s]);

		printf("tempo decorrido: %lF\n", tempo_decorrido);

		if(tempo_decorrido == chegada_cliente){
			printf("evento --> chegada!\n");
			if(fila < c){
				//existe pelo menos um servidor ocioso
				int livre = servidor_livre(saida_cliente, c);

				//tempo de atendimento gerado
				saida_cliente[livre] = tempo_decorrido +
					(-1.0/media_atendimento) * log(aleatorio());

				//tempo trabalhando naquele atendimento
				soma_atendimentos += saida_cliente[livre] - tempo_decorrido;
			}
			//se fila >= c, todos estão ocupados: o cliente só espera
			fila++;
			//gerando a chegada do próximo "cliente"
			chegada_cliente = tempo_decorrido +
				(-1.0/intervalo_chegadas) * log(aleatorio());

			//calculando qtd media de "clientes"
			en.soma_areas += en.numero_eventos * (tempo_decorrido - en.tempo_anterior);
			en.tempo_anterior = tempo_decorrido;
			en.numero_eventos++;

			ew_chegadas.soma_areas += ew_chegadas.numero_eventos * (tempo_decorrido - ew_chegadas.tempo_anterior);
			ew_chegadas.tempo_anterior = tempo_decorrido;
			ew_chegadas.numero_eventos++;
		}else{
			printf("evento --> saída! (servidor %d)\n", s);
			fila--;
			if(fila >= c){
				//tinha gente esperando: o servidor s começa o atendimento do próximo
				saida_cliente[s] = tempo_decorrido +
					(-1.0/media_atendimento) * log(aleatorio());

				//tempo trabalhando naquele atendimento
				soma_atendimentos += saida_cliente[s] - tempo_decorrido;
			}else{
				//ninguém esperando: o servidor s fica ocioso
				saida_cliente[s] = INFINITY;
			}

			//calculando qtd media de "clientes"
			en.soma_areas += en.numero_eventos * (tempo_decorrido - en.tempo_anterior);
			en.tempo_anterior = tempo_decorrido;
			en.numero_eventos--;


			ew_saidas.soma_areas += ew_saidas.numero_eventos * (tempo_decorrido - ew_saidas.tempo_anterior);
			ew_saidas.tempo_anterior = tempo_decorrido;
			ew_saidas.numero_eventos++;
		}
		printf("fila: %lu\n", fila);
		printf("**************\n\n");
		//getchar();
	}
	ew_chegadas.soma_areas += ew_chegadas.numero_eventos * (tempo_decorrido - ew_chegadas.tempo_anterior);
	ew_saidas.soma_areas += ew_saidas.numero_eventos * (tempo_decorrido - ew_saidas.tempo_anterior);
	double lambda = ew_chegadas.numero_eventos / tempo_decorrido;
	double en_final = en.soma_areas/tempo_decorrido;
	double ew_final = (ew_chegadas.soma_areas - ew_saidas.soma_areas)/ew_chegadas.numero_eventos;

	//NOVO (M/M/c): ocupação média de cada servidor = trabalho total / (tempo * c)
	printf("ocupação: %lF\n", soma_atendimentos/(tempo_decorrido * c));
	printf("E[N]: %lF\n", en_final);
	printf("E[W]: %lF\n", ew_final);

	printf("Erro de Little: %lF\n", en_final - (lambda * ew_final));

	free(saida_cliente);
	exit(0);
}
