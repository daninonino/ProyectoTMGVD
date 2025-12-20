# Makefile para el proyecto de Ventanas Deslizantes con CMS Decay
# ================================================================

CXX = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2
TARGET = temporal_analysis
SRC = main.cpp

# Colores para output
GREEN = \033[0;32m
BLUE = \033[0;34m
NC = \033[0m # No Color

all: $(TARGET)

$(TARGET): $(SRC)
	@echo "$(BLUE)Compilando $(TARGET)...$(NC)"
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SRC)
	@echo "$(GREEN)✓ Compilación exitosa!$(NC)"

run: $(TARGET)
	@echo "$(BLUE)Ejecutando análisis temporal...$(NC)"
	@echo ""
	./$(TARGET)

clean:
	@echo "$(BLUE)Limpiando archivos...$(NC)"
	rm -f $(TARGET)
	@echo "$(GREEN)✓ Limpieza completa$(NC)"

test: $(TARGET)
	@echo "$(BLUE)Ejecutando pruebas...$(NC)"
	@./$(TARGET) > output.txt 2>&1
	@echo "$(GREEN)✓ Resultados guardados en output.txt$(NC)"
	@cat output.txt

# Verificar instalación de dependencias
check:
	@echo "$(BLUE)Verificando entorno...$(NC)"
	@which g++ > /dev/null && echo "$(GREEN)✓ g++ instalado$(NC)" || echo "❌ g++ no encontrado"
	@g++ --version | head -n 1
	@echo ""
	@echo "Sistema operativo:"
	@uname -a

# Instalar dependencias en WSL Ubuntu
install-deps:
	@echo "$(BLUE)Instalando dependencias...$(NC)"
	sudo apt-get update
	sudo apt-get install -y g++ make build-essential
	@echo "$(GREEN)✓ Dependencias instaladas$(NC)"

help:
	@echo "Comandos disponibles:"
	@echo "  make          - Compila el proyecto"
	@echo "  make run      - Compila y ejecuta"
	@echo "  make test     - Ejecuta y guarda output"
	@echo "  make clean    - Limpia archivos compilados"
	@echo "  make check    - Verifica el entorno"
	@echo "  make install-deps - Instala dependencias en WSL"

.PHONY: all run clean test check install-deps help