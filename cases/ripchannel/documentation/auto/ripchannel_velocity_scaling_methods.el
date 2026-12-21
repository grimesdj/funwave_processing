;; -*- lexical-binding: t; -*-

(TeX-add-style-hook
 "ripchannel_velocity_scaling_methods"
 (lambda ()
   (TeX-add-to-alist 'LaTeX-provided-class-options
                     '(("article" "10pt")))
   (TeX-add-to-alist 'LaTeX-provided-package-options
                     '(("geometry" "margin=0.72in" "headheight=14pt")))
   (TeX-run-style-hooks
    "latex2e"
    "article"
    "art10"
    "geometry"
    "amsmath"
    "amssymb"
    "mathtools"
    "graphicx"
    "booktabs"
    "tabularx"
    "array"
    "microtype"
    "caption"
    "fancyhdr"
    "xcolor"
    "hyperref"
    "natbib"
    "units")
   (TeX-add-symbols
    "Uscale"
    "Umax"
    "Uex"
    "Hs"
    "lc")
   (LaTeX-add-labels
    "eq:utotal"
    "eq:uex"
    "eq:hbr"
    "eq:detam"
    "tab:coeff"
    "fig:coeff"
    "fig:Uscale"))
 :latex)

