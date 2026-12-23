compil1 : 
	gcc -o exe -Wall -Werror -Wfatal-errors exercice1.c VEGAS.c -lm

compil2 : 
	gcc -o exe -Wall -Werror -Wfatal-errors exercice2.c metropolis.c -lm

print2 :
	python3 visualizer2.py exercice2.txt 

print1 :
	python3 visualizer.py exercice1.txt 