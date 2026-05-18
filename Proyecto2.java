import java.util.Scanner;

public class Proyecto2 {

    // Tolerancia usada para saber cuando un pivote se puede considerar cero
    public static final double ERROR = 0.000000001;

    public static void main(String[] args) {
        Scanner entrada = new Scanner(System.in);

        System.out.println("\nProyecto 2 - Sistemas de ecuaciones lineales");

        // Se solicita la cantidad de variables que tendra el sistema
        System.out.print("Ingrese la cantidad de variables del sistema (2 a 5): ");
        int cantidadVariables = entrada.nextInt();

        // Validacion para trabajar solamente con sistemas dentro del rango pedido
        if (cantidadVariables < 2 || cantidadVariables > 5) {
            System.out.println("La cantidad de variables debe ser mayor que 1 y menor que 6.");
            entrada.close();
            return;
        }

        String[] variables = obtenerVariables(cantidadVariables);
        mostrarVariablesDisponibles(variables);

        double[][] matrizCoeficientes = new double[cantidadVariables][cantidadVariables];
        double[] terminosIndependientes = new double[cantidadVariables];

        // Paso 1: Leer los coeficientes y los terminos independientes de cada ecuacion
        System.out.println("\nIngrese los coeficientes de cada ecuacion.");
        for (int i = 0; i < cantidadVariables; i++) {
            System.out.println("\nEcuacion " + (i + 1));
            for (int j = 0; j < cantidadVariables; j++) {
                System.out.print("Coeficiente de " + variables[j] + ": ");
                matrizCoeficientes[i][j] = entrada.nextDouble();
            }
            System.out.print("Termino independiente: ");
            terminosIndependientes[i] = entrada.nextDouble();
        }

        // Paso 2: Resolver el sistema usando el metodo de Gauss-Jordan
        System.out.println("\nMetodo de Gauss-Jordan");

        double[] solucionGaussJordan = gaussJordan(copiarMatriz(matrizCoeficientes), copiarVector(terminosIndependientes));

        if (solucionGaussJordan == null) {
            System.out.println("No se puede resolver por Gauss-Jordan porque existe un pivote cero.");
        } else {
            imprimirSolucion(solucionGaussJordan, variables);
            System.out.println();
        }

        // Paso 3: Resolver el mismo sistema usando el metodo de la inversa
        System.out.println("Metodo de la Inversa");

        double[][] inversa = calcularInversa(copiarMatriz(matrizCoeficientes));

        if (inversa == null) {
            System.out.println("No se puede aplicar el metodo de la inversa porque la matriz no es invertible.");
        } else {
            double[] solucionInversa = multiplicarMatrizVector(inversa, terminosIndependientes);
            imprimirSolucion(solucionInversa, variables);
            System.out.println();
        }

        entrada.close();
    }

    // Define los nombres de las variables segun la cantidad ingresada
    public static String[] obtenerVariables(int cantidadVariables) {
        String[] variables = new String[cantidadVariables];

        if (cantidadVariables == 2) {
            variables[0] = "x";
            variables[1] = "y";
        } else if (cantidadVariables == 3) {
            variables[0] = "x";
            variables[1] = "y";
            variables[2] = "z";
        } else if (cantidadVariables == 4) {
            variables[0] = "w";
            variables[1] = "x";
            variables[2] = "y";
            variables[3] = "z";
        } else {
            variables[0] = "v";
            variables[1] = "w";
            variables[2] = "x";
            variables[3] = "y";
            variables[4] = "z";
        }

        return variables;
    }

    // Muestra en pantalla las variables que tendra el sistema
    public static void mostrarVariablesDisponibles(String[] variables) {
        System.out.print("\nLas variables seran: ");

        for (int i = 0; i < variables.length; i++) {
            System.out.print(variables[i]);

            if (i < variables.length - 1) {
                System.out.print(", ");
            }
        }

        System.out.println();
    }

    // Metodo de Gauss-Jordan: transforma la matriz hasta obtener la solucion
    public static double[] gaussJordan(double[][] matriz, double[] terminosIndependientes) {
        int cantidadVariables = terminosIndependientes.length;

        // Paso 1: Recorrer cada fila para trabajar con su pivote diagonal
        for (int i = 0; i < cantidadVariables; i++) {
            if (Math.abs(matriz[i][i]) < ERROR) {
                int filaCambio = buscarFilaConPivote(matriz, i, cantidadVariables);

                if (filaCambio == -1) {
                    return null;
                }

                cambiarFilas(matriz, i, filaCambio);

                double temporal = terminosIndependientes[i];
                terminosIndependientes[i] = terminosIndependientes[filaCambio];
                terminosIndependientes[filaCambio] = temporal;
            }

            double pivote = matriz[i][i];

            // Paso 2: Dividir el termino independiente y la fila entre el pivote
            terminosIndependientes[i] = terminosIndependientes[i] / pivote;
            for (int j = 0; j < cantidadVariables; j++) {
                matriz[i][j] = matriz[i][j] / pivote;
            }

            // Paso 3: Hacer cero los demas valores de la columna actual
            for (int j = 0; j < cantidadVariables; j++) {
                if (j != i) {
                    double factor = matriz[j][i];

                    terminosIndependientes[j] = terminosIndependientes[j] - terminosIndependientes[i] * factor;
                    for (int k = 0; k < cantidadVariables; k++) {
                        matriz[j][k] = matriz[j][k] - matriz[i][k] * factor;
                    }
                }
            }
        }

        // Paso 4: Al finalizar, el vector de terminos independientes contiene la solucion
        double[] solucion = new double[cantidadVariables];
        for (int i = 0; i < cantidadVariables; i++) {
            solucion[i] = terminosIndependientes[i];
        }

        return solucion;
    }

    // Metodo de la inversa: primero obtiene A^-1 y luego se usa para resolver el sistema
    public static double[][] calcularInversa(double[][] matriz) {
        int cantidadVariables = matriz.length;
        double[][] aumentada = new double[cantidadVariables][2 * cantidadVariables];

        // Paso 1: Formar la matriz aumentada con la identidad al lado derecho
        for (int i = 0; i < cantidadVariables; i++) {
            for (int j = 0; j < cantidadVariables; j++) {
                aumentada[i][j] = matriz[i][j];
            }

            for (int j = cantidadVariables; j < 2 * cantidadVariables; j++) {
                if (j - cantidadVariables == i) {
                    aumentada[i][j] = 1;
                } else {
                    aumentada[i][j] = 0;
                }
            }
        }

        // Paso 2: Convertir la parte izquierda en matriz identidad
        for (int columna = 0; columna < cantidadVariables; columna++) {
            if (Math.abs(aumentada[columna][columna]) < ERROR) {
                int filaCambio = buscarFilaConPivote(aumentada, columna, cantidadVariables);

                if (filaCambio == -1) {
                    return null;
                }

                cambiarFilas(aumentada, columna, filaCambio);
            }

            double pivote = aumentada[columna][columna];

            // Paso 3: Dividir toda la fila entre el pivote
            for (int j = 0; j < 2 * cantidadVariables; j++) {
                aumentada[columna][j] = aumentada[columna][j] / pivote;
            }

            // Paso 4: Hacer cero los demas elementos de la columna
            for (int fila = 0; fila < cantidadVariables; fila++) {
                if (fila != columna) {
                    double factor = aumentada[fila][columna];

                    for (int j = 0; j < 2 * cantidadVariables; j++) {
                        aumentada[fila][j] = aumentada[fila][j] - factor * aumentada[columna][j];
                    }
                }
            }
        }

        // Paso 5: Copiar el lado derecho, que ahora contiene la matriz inversa
        double[][] inversa = new double[cantidadVariables][cantidadVariables];
        for (int i = 0; i < cantidadVariables; i++) {
            for (int j = 0; j < cantidadVariables; j++) {
                inversa[i][j] = aumentada[i][j + cantidadVariables];
            }
        }

        return inversa;
    }

    // Busca una fila inferior que permita continuar si el pivote actual es cero
    public static int buscarFilaConPivote(double[][] matriz, int columna, int cantidadVariables) {
        for (int fila = columna + 1; fila < cantidadVariables; fila++) {
            if (Math.abs(matriz[fila][columna]) > ERROR) {
                return fila;
            }
        }

        return -1;
    }

    // Cambia dos filas de lugar dentro de una matriz
    public static void cambiarFilas(double[][] matriz, int fila1, int fila2) {
        double[] temporal = matriz[fila1];
        matriz[fila1] = matriz[fila2];
        matriz[fila2] = temporal;
    }

    // Multiplica la matriz inversa por los terminos independientes para obtener la solucion
    public static double[] multiplicarMatrizVector(double[][] matriz, double[] vector) {
        int cantidadVariables = vector.length;
        double[] resultado = new double[cantidadVariables];

        for (int i = 0; i < cantidadVariables; i++) {
            double suma = 0;

            for (int j = 0; j < cantidadVariables; j++) {
                suma = suma + matriz[i][j] * vector[j];
            }

            resultado[i] = suma;
        }

        return resultado;
    }

    // Copia la matriz para que un metodo no modifique los datos del otro metodo
    public static double[][] copiarMatriz(double[][] matriz) {
        int filas = matriz.length;
        int columnas = matriz[0].length;
        double[][] copia = new double[filas][columnas];

        for (int i = 0; i < filas; i++) {
            for (int j = 0; j < columnas; j++) {
                copia[i][j] = matriz[i][j];
            }
        }

        return copia;
    }

    // Copia el vector de terminos independientes
    public static double[] copiarVector(double[] vector) {
        double[] copia = new double[vector.length];

        for (int i = 0; i < vector.length; i++) {
            copia[i] = vector[i];
        }

        return copia;
    }

    // Muestra los resultados en consola
    public static void imprimirSolucion(double[] solucion, String[] variables) {
        for (int i = 0; i < solucion.length; i++) {
            System.out.printf("%s = %.8f%n", variables[i], solucion[i]);
        }
    }
}
