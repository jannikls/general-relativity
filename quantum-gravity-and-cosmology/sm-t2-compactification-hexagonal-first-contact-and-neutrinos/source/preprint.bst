ENTRY {author title note eprint} {} {}
INTEGERS { i total }
FUNCTION {authors}
{ #1 'i :=
  author num.names$ 'total :=
  { i total #1 + < }
  { i #1 >
      { i total = { " and " } { ", " } if$ write$ }
      'skip$ if$
    author i "{ff }{vv }{ll}{, jj}" format.name$ write$
    i #1 + 'i :=
  } while$
  ", " write$
}
FUNCTION {begin.bib}
{ "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {article}
{ "\bibitem{" cite$ * "}" * write$ newline$
  author empty$ 'skip$ 'authors if$
  "\emph{" title * "}" * write$ ", " write$ note write$
  eprint empty$ 'skip$ { ", \arx{" eprint * "}" * write$ } if$
  "." write$ newline$ newline$ }
FUNCTION {misc} { article }
FUNCTION {control} { skip$ }
FUNCTION {default.type} { article }
FUNCTION {end.bib}
{ "\end{thebibliography}" write$ newline$ }
READ
EXECUTE {begin.bib}
ITERATE {call.type$}
EXECUTE {end.bib}
