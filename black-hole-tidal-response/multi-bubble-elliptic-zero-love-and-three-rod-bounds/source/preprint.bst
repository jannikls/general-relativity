% Cite-order preprint bibliography, full lists and linked arXiv records
ENTRY { author title year url eprint } {} {}
INTEGERS { i n }
FUNCTION {begin.bib}
{ "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {end.bib}
{ newline$ "\end{thebibliography}" write$ newline$ }
FUNCTION {misc}
{ newline$
  "\bibitem{" cite$ * "}" * write$ newline$
  #1 'i := author num.names$ 'n :=
  { i n #1 + < }
  { i #1 >
      { i n = { n #2 > { ", and " } { " and " } if$ }
               { ", " } if$ write$ } 'skip$ if$
    author i "{f.~}{vv~}{ll}{, jj}" format.name$ write$
    i #1 + 'i := }
  while$
  ", " write$ newline$
  "\emph{" title * "}," * write$ newline$
  "\href{" url * "}{arXiv:" * eprint * "}" * write$
  " (" year * ")." * write$ newline$
}
FUNCTION {control} {}
FUNCTION {default.type} { misc }
READ
EXECUTE {begin.bib}
ITERATE {call.type$}
EXECUTE {end.bib}
