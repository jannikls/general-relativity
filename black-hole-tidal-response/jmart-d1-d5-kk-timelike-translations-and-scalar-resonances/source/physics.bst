ENTRY { byline title year eprint journal } {} {}
FUNCTION {misc} {}
FUNCTION {item}
{ newline$ "\bibitem{" cite$ * "}" * write$ newline$
  byline write$ ", " write$
  eprint empty$
    { "\href{https://www.edleaver.com/Misc/EdLeaver/Publications/AnalyticRepresentationForQuasinormalModesOfKerrBlackHoles.pdf}{\emph{" write$ title write$ "}}, " write$ journal write$ }
    { "\emph{" write$ title write$ "}, \href{https://arxiv.org/abs/" write$
      eprint write$ "}{arXiv:" write$ eprint write$ "}" write$ }
  if$
  " (" write$ year write$ ")." write$ newline$
}
READ
FUNCTION {begin} { "\begin{thebibliography}{99}\raggedright" write$ newline$ }
FUNCTION {end} { "\end{thebibliography}" write$ newline$ }
EXECUTE {begin}
ITERATE {item}
EXECUTE {end}
