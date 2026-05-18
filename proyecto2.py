ERROR = 0.000000001


# Funcion para asignar los nombres de las variables
def obtener_variables(cantidad):
    if cantidad == 2:
        return ["x", "y"]
    elif cantidad == 3:
        return ["x", "y", "z"]
    elif cantidad == 4:
        return ["w", "x", "y", "z"]
    else:
        return ["v", "w", "x", "y", "z"]


# Copia una matriz para no modificar la original
def copiar_matriz(matriz):
    copia = []

    for i in range(len(matriz)):
        copia.append(matriz[i].copy())

    return copia


# Metodo de Gauss-Jordan
def gauss_jordan(A, C):
    cantidad = len(C)

    for i in range(cantidad):
        pivote = A[i][i]

        # Si el pivote es cero, no se puede dividir
        if abs(pivote) < ERROR:
            return None

        # Dividir la fila entre el pivote
        C[i] = C[i] / pivote
        for j in range(cantidad):
            A[i][j] = A[i][j] / pivote

        # Hacer cero los demas valores de la columna
        for j in range(cantidad):
            if j != i:
                factor = A[j][i]
                C[j] = C[j] - C[i] * factor

                for k in range(cantidad):
                    A[j][k] = A[j][k] - A[i][k] * factor

    return C


# Metodo para calcular la inversa de la matriz
def calcular_inversa(A):
    cantidad = len(A)
    aumentada = []

    # Formar la matriz aumentada [A | I]
    for i in range(cantidad):
        fila = []

        for j in range(cantidad):
            fila.append(A[i][j])

        for j in range(cantidad):
            if i == j:
                fila.append(1)
            else:
                fila.append(0)

        aumentada.append(fila)

    # Aplicar Gauss-Jordan a la matriz aumentada
    for i in range(cantidad):
        pivote = aumentada[i][i]

        if abs(pivote) < ERROR:
            return None

        for j in range(2 * cantidad):
            aumentada[i][j] = aumentada[i][j] / pivote

        for j in range(cantidad):
            if j != i:
                factor = aumentada[j][i]

                for k in range(2 * cantidad):
                    aumentada[j][k] = aumentada[j][k] - aumentada[i][k] * factor

    # El lado derecho queda convertido en la matriz inversa
    inversa = []
    for i in range(cantidad):
        fila = []

        for j in range(cantidad):
            fila.append(aumentada[i][j + cantidad])

        inversa.append(fila)

    return inversa


# Multiplica la matriz inversa por los terminos independientes
def multiplicar(A, C):
    cantidad = len(C)
    resultado = []

    for i in range(cantidad):
        suma = 0

        for j in range(cantidad):
            suma = suma + A[i][j] * C[j]

        resultado.append(suma)

    return resultado


# Muestra la solucion obtenida
def imprimir_solucion(solucion, variables):
    for i in range(len(solucion)):
        print(f"{variables[i]} = {solucion[i]:.8f}")


print("\nProyecto 2 - Sistemas de ecuaciones lineales")

# Se pide la cantidad de variables
cantidad = int(input("Ingrese la cantidad de variables del sistema (2 a 5): "))

if cantidad < 2 or cantidad > 5:
    print("La cantidad de variables debe ser mayor que 1 y menor que 6.")
else:
    variables = obtener_variables(cantidad)

    print("\nLas variables seran: ", end="")
    for i in range(cantidad):
        print(variables[i], end="")

        if i < cantidad - 1:
            print(", ", end="")

    print()

    A = []
    C = []

    # Leer los coeficientes del sistema
    print("\nIngrese los coeficientes de cada ecuacion.")
    for i in range(cantidad):
        fila = []
        print(f"\nEcuacion {i + 1}")

        for j in range(cantidad):
            valor = float(input(f"Coeficiente de {variables[j]}: "))
            fila.append(valor)

        termino = float(input("Termino independiente: "))
        A.append(fila)
        C.append(termino)

    # Resolver por Gauss-Jordan
    print("\nMetodo de Gauss-Jordan")
    solucion_gauss = gauss_jordan(copiar_matriz(A), C.copy())

    if solucion_gauss is None:
        print("No se puede resolver por Gauss-Jordan porque existe un pivote cero.")
    else:
        imprimir_solucion(solucion_gauss, variables)
        print()

    # Resolver por el metodo de la inversa
    print("Metodo de la Inversa")
    inversa = calcular_inversa(copiar_matriz(A))

    if inversa is None:
        print("No se puede aplicar el metodo de la inversa porque la matriz no es invertible.")
    else:
        solucion_inversa = multiplicar(inversa, C)
        imprimir_solucion(solucion_inversa, variables)
        print()
