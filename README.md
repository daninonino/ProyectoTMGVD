# ProyectoTMGVD
Para la compilación sólo basta ejecutar el comando "make run", y tener el Makefile en el mismo directorio que el archivo main.cpp.

Debido al considerable volumen de los datos genómicos procesados y a las restricciones de almacenamiento de la plataforma GitHub, los datasets utilizados no se encuentran alojados directamente en este repositorio. Con el objetivo de garantizar la reproducibilidad de los experimentos, proporcionamos a continuación los enlaces a las fuentes originales y repositorios externos desde donde fueron obtenidos:

- https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?SeqType_s=Nucleotide&VirusLineage_ss=Severe%20acute%20respiratory%20syndrome%20coronavirus%202,%20taxid:2697049&Lineage_s=B.1.1.529
- https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?SeqType_s=Nucleotide&VirusLineage_ss=Severe%20acute%20respiratory%20syndrome%20coronavirus%202,%20taxid:2697049&Lineage_s=B.1.617.2

  
Con el objetivo de evaluar la sensibilidad del algoritmo ante cambios dinámicos en la población viral, se construyó un flujo de datos (stream) sintético mediante la concatenación secuencial de los archivos en el orden: Dataset 1 $\rightarrow$ Dataset 1 $\rightarrow$ Dataset 2. En esta configuración, el Dataset 1 corresponde a secuencias de la variante Delta, mientras que el Dataset 2 corresponde a la variante Omicron.Esta disposición artificial fue diseñada específicamente para forzar la aparición de anomalías.
