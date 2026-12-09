# ThermoML parser fixtures

These XML excerpts retain the compound and sample records and complete numeric
rows for the listed series. The citation element retains its DOI. The parser
tests pin the excerpt bytes separately from the published XML.

| Fixture | Published ThermoML and series | SHA-256 of published XML |
| --- | --- | --- |
| pure-vapor-pressure.xml | [10.1016/j.fluid.2010.09.023](https://trc.nist.gov/ThermoML/10.1016/j.fluid.2010.09.023.xml), series 1 and 5 | `1f473fdeef586645ecf6de835ae2a036c30d9a0cf8071e07bb04dac3f50329b2` |
| methane-pentane-vle.xml | [10.1016/j.fluid.2017.10.023](https://trc.nist.gov/ThermoML/10.1016/j.fluid.2017.10.023.xml), series 3–5 | `853383e2616777efb8d83838d154c05202b34195545aae37edc60dfe914044ce` |

Archive citation and use basis are recorded by [NIST TRC](https://trc.nist.gov/ThermoML/)
and the [ThermoML/Data Archive catalog record](https://catalog.data.gov/dataset/thermoml-data-archive).
The [IUPAC ThermoML schema](https://trc.nist.gov/ThermoML.xsd) defines the field names.
