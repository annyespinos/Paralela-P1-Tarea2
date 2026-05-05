#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <mpi.h>

#define N 150

void aleatorios(double **matrizOriginal){
    
    double numero;
    for(int i=0; i<N; i++){
        for(int j=0; j<N; j++){

            // Diagonal
            if(i==j){
                matrizOriginal[i][j]=1;
            }
             else{
                numero= ((rand()%100)/10000);
                matrizOriginal[i][j]=numero;
            }
            
        }
    }
}
//Funcion para calcular los datos
void calcular(double **matrizOriginal, double *vector, double *vectorAux, int tamvec){
    
    double suma=0, maximoAbsoluto=0, maximo=0, posicion=0;
    int contador = 0;

    // Recorremos la matriz
    for(int i=0; i<tamvec; i++){
        for(int j=0; j<N; j++){
            suma = suma + (matrizOriginal[i][j]*vector[j]); // Suma de los productos
            //printf("matriz: %f, vector: %f, suma: %f\n", matrizOriginal[i][j], vector[j], suma);
        }

        vectorAux[i]=suma; // Guardamos el valor de la suma en el vector auxiliar
        suma=0; // Reiniciamos la suma
    }
}

//Imprimir la informacion en un fichero
void informacion(char *nombreMatriz, double *vector, int nproces, double tiempo, int iteraciones){

    FILE *fichero;

    fichero = fopen("resultados.txt", "w");

    fprintf(fichero, "Nombre del fichero de la matriz: %s\n", nombreMatriz);
    fprintf(fichero, "Nombre del fichero resultado: resultados.txt\n");

    fprintf(fichero, "Los maximos son: ");
    for(int i=0; i<iteraciones; i++){
        fprintf(fichero, "%1.1f ", vector[i]);
    }
    fprintf(fichero, "\n");

    fprintf(fichero, "Numeros de procesos: %d\n", nproces);
    fprintf(fichero, "Tiempo de ejecucion: %1.2f\n", tiempo);

    fclose(fichero);
}

int main(int argc, char *argv[]){

    int nproces, myrank, iteraciones, filasPorProceso, resto, iterador;
    double sumaCuadrados=0;
    

    MPI_Status status;

    // Inicialización de MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &nproces);
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);

    double vectorResultado[nproces];

    //Recogemos los argumentos pasados por parametro
    iteraciones = atoi(argv[2]);

    //Dividimos la carga que va a tener cada proceso
    filasPorProceso = N/nproces;
    resto = N%nproces;

    //Reservamos memoria para vectores auxiliares del gatherv
    int *filas, *desplazamientos;
    filas = (int *) malloc(sizeof(int) * nproces);
    desplazamientos = (int *) malloc(sizeof(int) * nproces);

    if(myrank == 0){

        double **matrizOriginal;
        double *vector, *vectorAux, *aux;
        int extra, inicio;
        clock_t start, end;
        double cpu_time_used;
        

        //Intentamos leer el fichero
        FILE *fichero; 
        fichero = fopen(argv[1], "rb");

        //Reseervamos memoria para la matriz
        matrizOriginal = (double**) malloc(sizeof(double*) * N);
        for(int i=0; i<N; i++){
            matrizOriginal[i] = (double*) malloc(sizeof(double) * N);
        }

        //Reservamos memoria e inicializamos al vector
        vector = (double *) malloc(sizeof(double) * N);
        vectorAux = (double *) malloc(sizeof(double) * filasPorProceso);
        aux = (double *) malloc(sizeof(double) * iteraciones);
        for(int i=0; i<N; i++){
            vector[i] = 1;
        }

        if(fichero == NULL){
            //Rellenamos la matriz con numeros aleatorios
            aleatorios(matrizOriginal);
        }
        else{
            //Guardamos los valores en la matriz
            for(int i=0; i<N; i++){
                fread(matrizOriginal[i], sizeof(double), N, fichero);
            }
        }

        //Rellenamos manualmente para la posicion 0, los desplazamientos y el numero de datos
        filas[0] = filasPorProceso;
        desplazamientos[0] = 0; 

        //Emezamos a contar
        start = clock();      

        //Mandamos la parte de la matriz correspondiente a cada proceso
        for(int i=1; i < nproces; i++){

            //Declaramos donde empieza y termina cada parte de la matriz que vamos a enviar
            inicio = filasPorProceso*i;
            extra = filasPorProceso*i+filasPorProceso;
            if(i == nproces-1) extra = extra + resto;

            int ctn=0;

            //Enviamos la matriz
            for(int j=inicio; j<extra; j++){
                ctn++;
                MPI_Send(&matrizOriginal[j][0], N, MPI_DOUBLE, i, 0, MPI_COMM_WORLD);
            }
            //printf("%d. Hemos enviado de la fila %d a la fila %d, y enviado %d\n",i, inicio, extra, ctn);
            
            //metemos dentro del array los datos que vamos a enviar y los desplazamientos que vamos a hacer de cada demonio
            filas[i] = extra-inicio;
            desplazamientos[i] = inicio;
            //printf("filas vector: %d - Se desplaza: %d\n", filas[i], desplazamientos[i]);
        }

        //Iteramos tantas veces como nos hayan pasado por argumentos
        for(iterador = 0; iterador<iteraciones; iterador++){
            
            //Enviamos en modo broadcast el vector con el que vamos a trabajar en esta iteracion, y los desplazamientos
            MPI_Bcast(&vector[0], N, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            MPI_Bcast(&filas[0], nproces, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(&desplazamientos[0], nproces, MPI_INT, 0, MPI_COMM_WORLD);

            //Hacemos el producto matriz de nuestra parte de la matriz
            calcular(matrizOriginal, vector, vectorAux, filasPorProceso);

            if(iterador>0){
                for (int i = 0; i < filasPorProceso; i++) {
                    vectorAux[i] = vector[i] - vectorAux[i];
                }
            }

            for (int i = 0; i < filasPorProceso; i++) {
                sumaCuadrados = sumaCuadrados + (vectorAux[i] * vectorAux[i]);
            }

            for (int i = 0; i < filasPorProceso; i++) {
                    vectorAux[i] = vectorAux[i]  / sumaCuadrados;
            }
            

            //printf("%1.1f ", maximo);
            vectorResultado[0] = sumaCuadrados;

            MPI_Allgather(vectorResultado, 1, MPI_DOUBLE, vectorResultado, 1, MPI_DOUBLE, MPI_COMM_WORLD);

            aux[iterador]=sumaCuadrados;

            sumaCuadrados = 0;

            //Machacamos el vector antiguo con el nuevo, pero solo la parte que le corresponde a este proceso, el resto no se toca
            MPI_Gatherv(vectorAux, filasPorProceso, MPI_DOUBLE, vector, filas, desplazamientos, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            
        }

        for(int l=0; l<iteraciones; l++){
            printf("%1.1f\n", aux[l]);
        }

        //Cerramos el reloj
        end = clock();
        cpu_time_used = ((double)(end-start))/CLOCKS_PER_SEC;

        printf("El tiempo de proceso es de: %f\n", cpu_time_used);

        //Imprimimos en un fichero los resultados de la ejecucion
        informacion(argv[1], aux, nproces, cpu_time_used, iteraciones);

    }
    else{

        double **matrizOriginal;
        double *vector, *vectorAux;
        
        //Reservamos memoria para los vectores
        vector = (double *) malloc(sizeof(double) * N);
        vectorAux = (double *) malloc(sizeof(double) * N);

        //Si eres el ultimo proceso tienes mas filas
        if(myrank == nproces-1) filasPorProceso += resto;

        //Reservamos memoria para el trozo de la matriz Original
        matrizOriginal = (double **) malloc(sizeof(double*) * filasPorProceso);
        for(int i=0; i<filasPorProceso; i++){
            matrizOriginal[i] = (double*) malloc(sizeof(double)*N);
        }

        int ctn=0;
        
        //Recibimos nuestra parte proporcional de la matriz
        for(int j=0; j<filasPorProceso; j++){
            ctn++;
            MPI_Recv(&matrizOriginal[j][0], N, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD, &status);
        }
        //printf("Hemos recibido de la fila 0 a la fila %d, y recibido %d\n", filasPorProceso, ctn);

         //Empezamos a iterar
        for(iterador = 0; iterador<iteraciones; iterador++){

            //Recibimos el broadcast de los vectores auxiliares para el gatherv y el vector con el q trabajar
            MPI_Bcast(&vector[0], N, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            MPI_Bcast(&filas[0], nproces, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(&desplazamientos[0], nproces, MPI_INT, 0, MPI_COMM_WORLD);

            //Hacemos el producto matriz de nuestra parte de la matriz
            calcular(matrizOriginal, vector, vectorAux, filasPorProceso);

            if(iterador>0){
                for (int i = 0; i < filasPorProceso; i++) {
                    vectorAux[i] = vector[i] - vectorAux[i];
                }
            }

            for (int i = 0; i < filasPorProceso; i++) {
                sumaCuadrados = sumaCuadrados + (vectorAux[i] * vectorAux[i]);
            }

            for (int i = 0; i < filasPorProceso; i++) {
                    vectorAux[i] = vectorAux[i]  / sumaCuadrados;
            }

            //printf("%1.1f ", maximo);
            vectorResultado[0] = sumaCuadrados;

            MPI_Allgather(vectorResultado, 1, MPI_DOUBLE, vectorResultado, 1, MPI_DOUBLE, MPI_COMM_WORLD);

            //Pasamos los resultados obtenidos al vector en el desplazamiento que nos corresponde
            MPI_Gatherv(vectorAux, filasPorProceso, MPI_DOUBLE, vector, filas,desplazamientos, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        }
    }

    MPI_Finalize();
}