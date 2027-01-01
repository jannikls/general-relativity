ENTRY {author title year eprint journal doi} {} {}
FUNCTION {article}
{ "\bibitem{" write$ cite$ write$ "}" write$ newline$
  author write$ ", " write$ title write$ ", " write$ newline$
  journal empty$
    { "(" write$ year write$ "), " write$ }
    { "\href{https://doi.org/" write$ doi write$ "}{" write$ journal write$ "}, " write$ }
  if$
  "\href{https://arxiv.org/abs/" write$ eprint write$ "}{arXiv:" write$ eprint write$ "}." write$ newline$
}
FUNCTION {control} {}
FUNCTION {default.type} { article }
READ
FUNCTION {begin.bib} { "\begin{thebibliography}{99}\raggedright\interlinepenalty=10000\relax" write$ newline$ }
EXECUTE {begin.bib}
ITERATE {call.type$}
FUNCTION {end.bib} { "\end{thebibliography}" write$ newline$ }
EXECUTE {end.bib}
