// Generated with tools/compile_pharmcat_v340.py from PharmCAT v3.4.0 CPIC data.
// https://github.com/PharmGKB/PharmCAT/tree/v3.4.0/src/main/resources/org/pharmgkb/pharmcat/phenotype
// PharmCAT MPL-2.0 https://mozilla.org/MPL/2.0/ . Source file SHA-256 below each gene.
// Scores are quarter units for activity genes. Other genes use qualitative labels only.
pub(super) const VERSION: &str = "PharmCAT_3.4.0_CPIC_2026-07-13-11-40";
pub(super) fn function(gene: &str, allele: &str) -> Option<Function> {
    use Function::*;
    Some(match gene {
        // 0be6a065e6f884a80319a97143d7d12eb8b4639c8965c757956b8d823a59d692
        "CYP2C19" => match allele {
            "*1" | "*11" | "*13" | "*15" | "*18" |
            "*28" | "*38" => Normal,
            "*2" | "*3" | "*4" | "*5" | "*6" |
            "*7" | "*8" | "*22" | "*24" | "*35" |
            "*36" | "*37" => Null,
            "*9" | "*10" | "*16" | "*19" | "*25" |
            "*26" => Reduced,
            "*17" => Increased,
            _ => return None,
        },
        // 14bddb57b93f36d68ece5f1f365d26c48b626cd0ae01974d11a9819ab3c68abf
        "CYP2C9" => match allele {
            "*1" | "*9" => Score(4),
            "*2" | "*4" | "*5" | "*8" | "*11" |
            "*12" | "*14" | "*16" | "*23" | "*26" |
            "*28" | "*29" | "*30" | "*31" | "*37" |
            "*38" | "*44" | "*46" | "*50" | "*55" |
            "*61" => Score(2),
            "*3" | "*6" | "*13" | "*15" | "*24" |
            "*25" | "*33" | "*35" | "*39" | "*42" |
            "*43" | "*45" | "*52" => Score(0),
            _ => return None,
        },
        // 240cb8a78c68b0cdcb85cb56ed38c94630417a1f070f43bf373d4f6456644555
        "CYP2D6" => match allele {
            "*1" | "*2" | "*13 + *1" | "*13 + *2" | "*17x2" |
            "*27" | "*29x2" | "*33" | "*34" | "*35" |
            "*39" | "*45" | "*46" | "*48" | "*53" |
            "*68 + *2" => Score(4),
            "*1x2" | "*2x2" | "*13 + *1x2" | "*27x2" | "*35x2" |
            "*45x2" => Score(8),
            "*1x≥3" | "*2x≥3" => AtLeast(12),
            "*3" | "*3x2" | "*4" | "*4x2" | "*4x≥3" |
            "*5" | "*6" | "*6x2" | "*7" | "*8" |
            "*11" | "*12" | "*13" | "*13 + *68x2 + *4" | "*15" |
            "*18" | "*19" | "*20" | "*21" | "*31" |
            "*36" | "*36x2" | "*38" | "*40" | "*42" |
            "*44" | "*47" | "*51" | "*56" | "*60" |
            "*62" | "*68" | "*68 + *4" | "*69" | "*81" |
            "*92" | "*96" | "*99" | "*100" | "*101" |
            "*114" | "*120" | "*124" | "*129" | "*143" |
            "*144" | "*156" | "*161" => Score(0),
            "*9" | "*10" | "*32" | "*36 + *10" | "*36x2 + *10" |
            "*41" | "*52" | "*91" | "*109" | "*119" |
            "*132" => Score(1),
            "*9x2" | "*10x2" | "*14" | "*17" | "*29" |
            "*36 + *10x2" | "*36x2 + *10x2" | "*41x2" | "*49" | "*50" |
            "*54" | "*55" | "*59" => Score(2),
            "*41x3" => Score(3),
            _ => return None,
        },
        // b9e468f18d074710d0fd8e6820a4aaafb5baac402bea1d7bd53860b0f1826cdd
        "DPYD" => match allele {
            "Reference" | "c.46C>G" | "c.62G>A" | "c.85T>C (*9A)" | "c.313G>A" |
            "c.343A>G" | "c.451A>G" | "c.496A>G" | "c.498G>A" | "c.525G>A" |
            "c.775A>G" | "c.929T>C" | "c.934C>T" | "c.967G>A" | "c.1003G>T (*11)" |
            "c.1108A>G" | "c.1180C>T" | "c.1181G>T" | "c.1218G>A" | "c.1260T>A" |
            "c.1278G>T" | "c.1294G>A" | "c.1349C>T" | "c.1358C>G" | "c.1371C>T" |
            "c.1403C>A" | "c.1519G>A" | "c.1543G>A" | "c.1577C>G" | "c.1601G>A (*4)" |
            "c.1615G>A" | "c.1627A>G (*5)" | "c.1682G>T" | "c.1796T>C" | "c.1896T>C" |
            "c.1905C>G" | "c.1906A>C" | "c.1990G>T" | "c.2161G>A" | "c.2186C>T" |
            "c.2194G>A (*6)" | "c.2195T>G" | "c.2303C>A" | "c.2336C>A" | "c.2482G>A" |
            "c.2582A>G" | "c.2623A>C" | "c.2656C>T" | "c.2657G>A (*9B)" | "c.2915A>G" |
            "c.2921A>T" | "c.2977C>T" | "c.2978T>G" | "c.3049G>A" | "c.3061G>C" |
            "c.3067C>A" => Score(4),
            "c.61C>T" | "c.295_298delTCAT (*7)" | "c.601A>C" | "c.632A>G" | "c.703C>T (*8)" |
            "c.1024G>A" | "c.1057C>T" | "c.1156G>T (*12)" | "c.1475C>T" | "c.1484A>G" |
            "c.1679T>G (*13)" | "c.1774C>T" | "c.1775G>A" | "c.1777G>A" | "c.1898delC (*3)" |
            "c.1905+1G>A (*2A)" | "c.2021G>A" | "c.2639G>T" | "c.2872A>G" | "c.2933A>G" |
            "c.2983G>T (*10)" => Score(0),
            "c.557A>G" | "c.868A>G" | "c.1129-5923C>G" | "c.1129-5923C>G, c.1236G>A (HapB3)" | "c.1314T>G" |
            "c.2279C>T" | "c.2846A>T" => Score(2),
            _ => return None,
        },
        // 2e830848807661ce2f0445599c480345c0314f39c514cf909a7fb56c5f97e729
        "NUDT15" => match allele {
            "*1" => Normal,
            "*3" | "*4" | "*6" | "*7" | "*9" |
            "*10" | "*13" | "*14" | "*17" | "*18" |
            "*19" => Null,
            "*5" | "*8" => Reduced,
            _ => return None,
        },
        // ae0618b3b8089041beb596b3af87b7f45b3a89ca04f7da64c22a15bee73191f9
        "SLCO1B1" => match allele {
            "*1" | "*37" => Normal,
            "*5" | "*9" | "*15" | "*23" | "*31" |
            "*39" | "*41" | "*45" | "*47" | "*48" |
            "*49" => Null,
            "*14" | "*20" => Increased,
            _ => return None,
        },
        // dc7db2eb44b0a372d9afacdb609680c4e84d14897513312d8ad2adcd5829506f
        "TPMT" => match allele {
            "*1" => Normal,
            "*2" | "*3A" | "*3B" | "*3C" | "*4" |
            "*5" | "*6" | "*7" | "*10" | "*11" |
            "*13" | "*14" | "*15" | "*16" | "*17" |
            "*18" | "*20" | "*21" | "*22" | "*23" |
            "*25" | "*26" | "*27" | "*28" | "*29" |
            "*31" | "*33" | "*34" | "*37" | "*38" |
            "*39" | "*41" | "*42" | "*43" | "*44" |
            "*45" | "*46" | "*47" => Null,
            "*8" => Reduced,
            _ => return None,
        },
        _ => return None,
    })
}

#[derive(Clone, Copy)]
pub(super) enum Function {
    Null, Normal, Reduced, Increased, Score(u8), AtLeast(u8),
}

// Additional PharmCAT v3.4.0 function classes. The input is the release JAR's
// org/pharmgkb/pharmcat/phenotype/{gene}.json, extracted as cat-{gene}.json.
pub(super) fn class(gene: &str, allele: &str) -> Option<&'static str> {
    Some(match gene {
        // bfdcf259d5175a51e89e84ca3ddc8d0805bfdd5284ab5e8d0a6765e4906d9f32
        "CYP3A4" => match allele {
            "*1" => "Normal function",
            "*6" | "*20" | "*26" => "No function",
            "*8" | "*11" | "*12" | "*13" |
            "*16" | "*17" | "*18" | "*22" => "Decreased function",
            _ => return None,
        },
        // 3de2ece47c53cbd8923d35e233312b9bedfa6ffffdb27667e6ea441f60088a13
        "CYP3A5" => match allele {
            "*1" => "Normal function",
            "*3" | "*6" | "*7" => "No function",
            "*8" | "*9" => "Unknown function",
            _ => return None,
        },
        // 56658d5f17fdb26727d231b6dc8ddea6603ac17b84b8b254b62822a41bb10209
        "UGT1A1" => match allele {
            "*1" => "Normal function",
            "*6" | "*27" | "*28" | "*37" |
            "*80+*28" | "*80+*37" => "Decreased function",
            "*36" => "Increased function",
            "*80" => "Unknown function",
            _ => return None,
        },
        // 7e626827c6f5c2102477c9fe9bc66467156bf91e5c7ec2a9877e837e9d380205
        "CYP2B6" => match allele {
            "*1" | "*2" | "*5" | "*17" |
            "*31" | "*32" => "Normal function",
            "*3" | "*10" | "*11" | "*14" |
            "*15" | "*21" | "*22" | "*23" |
            "*24" | "*25" | "*27" | "*33" |
            "*35" | "*44" | "*45" | "*46" |
            "*47" | "*48" | "*49" => "Uncertain function",
            "*4" => "Increased function",
            "*6" | "*7" | "*9" | "*19" |
            "*20" | "*26" | "*29" | "*34" |
            "*36" | "*37" | "*39" | "*40" |
            "*41" | "*42" | "*43" => "Decreased function",
            "*8" | "*12" | "*13" | "*18" |
            "*28" | "*30" | "*38" => "No function",
            _ => return None,
        },
        // 98360dcd520d6440f89447fd9354fd7a2c6539036bac283063b5dd7c61370e82
        "NAT2" => match allele {
            "*1" | "*4" => "Increased function",
            "*5" | "*6" | "*7" | "*14" |
            "*15" | "*16" | "*19" | "*29" |
            "*30" | "*31" | "*32" | "*33" |
            "*34" | "*35" | "*36" | "*37" |
            "*38" | "*39" | "*40" | "*46" |
            "*47" | "*48" | "*49" | "*50" |
            "*52" | "*53" | "*56" | "*58" |
            "*59" | "*62" | "*63" | "*64" |
            "*66" | "*67" | "*68" | "*69" |
            "*70" | "*72" | "*73" | "*75" => "Decreased function",
            "*10" | "*21" | "*27" | "*41" |
            "*42" | "*43" | "*44" | "*45" |
            "*51" | "*54" => "Uncertain function",
            "*55" | "*57" | "*60" | "*61" |
            "*65" | "*71" | "*74" => "Unknown function",
            _ => return None,
        },
        // 3893fa6d55cce005fbd01f89b35478f2159cdba51194350e70c43f68ea68f984
        "RYR1" => match allele {
            "Reference" | "c.418G>A" | "c.2447C>T" | "c.2797G>A" |
            "c.3224G>A" | "c.4024A>G" | "c.4055C>G" | "c.4178A>G" |
            "c.4711A>G" | "c.4999C>T" | "c.5036G>A" | "c.5317C>T" |
            "c.5360C>T" | "c.6178G>T" | "c.6670C>T" | "c.6961A>G" |
            "c.7025A>G" | "c.7816T>A" | "c.8327C>T" | "c.8360C>G" |
            "c.9353C>T" | "c.10097G>A" | "c.10616G>A" | "c.10747G>C" |
            "c.11266C>G" | "c.11798A>G" | "c.12310G>C" | "c.12406C>A" |
            "c.12881C>T" | "c.12884C>T" | "c.13502C>T" | "c.13513G>C" |
            "c.14168G>A" | "c.14510delA" => "Normal function",
            "c.38T>G" | "c.97A>G" | "c.103T>C" | "c.130C>T" |
            "c.455C>A" | "c.463C>A" | "c.487C>T" | "c.488G>T" |
            "c.529C>T" | "c.533A>G" | "c.742G>A" | "c.742G>C" |
            "c.982C>T" | "c.1021G>A" | "c.1021G>C" | "c.1024G>A" |
            "c.1201C>T" | "c.1202G>A" | "c.1202G>T" | "c.1390C>A" |
            "c.1565A>C" | "c.1565A>G" | "c.1589G>A" | "c.1597C>T" |
            "c.1615T>C" | "c.1615T>G" | "c.1630G>T" | "c.1654C>T" |
            "c.1840C>T" | "c.1841G>T" | "c.3166G>C" | "c.5183C>T" |
            "c.6349G>C" | "c.6387C>G" | "c.6487C>T" | "c.6488G>A" |
            "c.6488G>C" | "c.6488G>T" | "c.6502G>A" | "c.6599C>T" |
            "c.6617C>G" | "c.6617C>T" | "c.6628G>T" | "c.6757C>T" |
            "c.6838G>A" | "c.7007G>A" | "c.7035C>A" | "c.7042_7044delGAG" |
            "c.7043A>G" | "c.7048G>A" | "c.7060G>A" | "c.7063C>T" |
            "c.7076G>A" | "c.7084G>A" | "c.7090T>G" | "c.7123G>A" |
            "c.7123G>C" | "c.7124G>C" | "c.7282G>A" | "c.7291G>A" |
            "c.7291G>T" | "c.7292A>T" | "c.7300G>A" | "c.7304G>A" |
            "c.7304G>T" | "c.7310C>T" | "c.7354C>T" | "c.7358T>C" |
            "c.7360C>T" | "c.7361G>A" | "c.7372C>T" | "c.7373G>A" |
            "c.7373G>T" | "c.7522C>T" | "c.7523G>A" | "c.7879G>C" |
            "c.8026C>T" | "c.8189A>G" | "c.9310G>A" | "c.11315G>A" |
            "c.11708G>A" | "c.11958C>G" | "c.11969G>T" | "c.12149C>A" |
            "c.12700G>C" | "c.12700G>T" | "c.14209C>T" | "c.14210G>A" |
            "c.14477C>T" | "c.14497C>T" | "c.14512C>G" | "c.14539G>C" |
            "c.14545G>A" | "c.14627A>G" | "c.14803G>A" | "c.14918C>T" => "Malignant Hyperthermia associated",
            "c.51_53del" | "c.119G>C" | "c.131G>A" | "c.152C>A" |
            "c.178G>A" | "c.178G>T" | "c.190T>C" | "c.212C>A" |
            "c.251C>T" | "c.467G>A" | "c.479A>G" | "c.488G>A" |
            "c.493G>A" | "c.496G>A" | "c.497A>G" | "c.526G>A" |
            "c.528G>T" | "c.533A>C" | "c.625G>A" | "c.641C>T" |
            "c.652G>A" | "c.677T>A" | "c.680A>T" | "c.946C>T" |
            "c.947G>T" | "c.992_994dup" | "c.1100G>A" | "c.1100G>T" |
            "c.1144C>A" | "c.1201C>A" | "c.1201C>G" | "c.1209C>G" |
            "c.1411C>T" | "c.1422G>T" | "c.1453A>G" | "c.1459C>G" |
            "c.1460T>C" | "c.1475G>A" | "c.1553T>C" | "c.1597C>A" |
            "c.1598G>A" | "c.1834G>C" | "c.2050G>C" | "c.2122G>A" |
            "c.2537C>T" | "c.2654G>A" | "c.2924G>A" | "c.2996G>A" |
            "c.3095G>A" | "c.3127C>T" | "c.3166G>A" | "c.3172G>A" |
            "c.3418C>T" | "c.3527C>T" | "c.3656A>C" | "c.3667G>A" |
            "c.4400A>G" | "c.4747C>T" | "c.4763C>T" | "c.4775C>T" |
            "c.5024T>C" | "c.5033A>G" | "c.5132A>G" | "c.5186T>G" |
            "c.5341T>C" | "c.5440A>G" | "c.5441T>A" | "c.5890C>T" |
            "c.6037A>C" | "c.6302T>A" | "c.6304G>C" | "c.6377G>A" |
            "c.6388G>A" | "c.6478G>A" | "c.6544A>T" | "c.6548G>A" |
            "c.6612C>G" | "c.6635T>A" | "c.6640G>A" | "c.6671G>A" |
            "c.6710G>A" | "c.6742C>T" | "c.6743G>A" | "c.6847A>C" |
            "c.7018T>C" | "c.7032G>C" | "c.7036G>A" | "c.7073T>A" |
            "c.7075C>T" | "c.7085A>G" | "c.7089C>G" | "c.7097C>G" |
            "c.7099G>A" | "c.7112A>G" | "c.7199A>G" | "c.7210G>A" |
            "c.7307G>A" | "c.7317G>C" | "c.7355G>A" | "c.7355G>C" |
            "c.7385C>T" | "c.7487C>T" | "c.7522C>G" | "c.7528T>C" |
            "c.7625G>A" | "c.7760A>G" | "c.7771C>G" | "c.7771C>T" |
            "c.7777C>G" | "c.7778G>A" | "c.7787C>T" | "c.7879G>A" |
            "c.8005G>A" | "c.8054C>T" | "c.8188G>C" | "c.8198G>A" |
            "c.8290G>A" | "c.8518C>T" | "c.8527T>C" | "c.8600T>A" |
            "c.8638G>A" | "c.8654C>G" | "c.8729C>T" | "c.8926C>T" |
            "c.9152G>A" | "c.9268G>A" | "c.9356G>A" | "c.9499C>T" |
            "c.9635A>G" | "c.9649T>C" | "c.9652G>A" | "c.9676G>C" |
            "c.9758T>C" | "c.9797T>C" | "c.9848G>A" | "c.9850T>A" |
            "c.9868G>A" | "c.10042C>T" | "c.10043G>A" | "c.10100A>G" |
            "c.10229C>A" | "c.10237A>T" | "c.10252A>G" | "c.10556C>T" |
            "c.10750G>C" | "c.10891G>T" | "c.11086G>C" | "c.11120G>T" |
            "c.11126C>T" | "c.11132C>T" | "c.11314C>T" | "c.11416G>A" |
            "c.11518G>A" | "c.11723A>T" | "c.11748T>G" | "c.11813G>A" |
            "c.11947C>T" | "c.11953T>C" | "c.12028G>A" | "c.12064A>G" |
            "c.12115A>T" | "c.12121C>T" | "c.12242C>T" | "c.12355A>T" |
            "c.12383C>T" | "c.12398A>G" | "c.12413T>C" | "c.12532G>A" |
            "c.12533G>T" | "c.12553G>A" | "c.12689T>G" | "c.12848A>T" |
            "c.13505A>G" | "c.13672C>T" | "c.13673G>A" | "c.13702C>G" |
            "c.13760C>T" | "c.13913G>A" | "c.13918A>G" | "c.13934G>A" |
            "c.13990T>C" | "c.13994_13995delTCinsCT" | "c.14002C>T" | "c.14051T>C" |
            "c.14126C>T" | "c.14186A>C" | "c.14197T>G" | "c.14201G>A" |
            "c.14270G>A" | "c.14364+1G>T" | "c.14387A>G" | "c.14422_14423delinsAA" |
            "c.14424C>A" | "c.14449A>T" | "c.14458G>A" | "c.14458G>T" |
            "c.14471T>C" | "c.14509C>G" | "c.14524G>A" | "c.14558C>T" |
            "c.14567C>G" | "c.14581C>T" | "c.14582G>A" | "c.14639T>C" |
            "c.14678G>A" | "c.14680G>A" | "c.14693T>C" | "c.14782A>G" |
            "c.14813T>C" | "c.14814C>G" | "c.14817C>A" | "c.14818G>A" |
            "c.14825G>T" | "c.14879T>A" | "c.14968A>G" | "c.15059G>C" |
            "c.15060G>C" => "Uncertain function",
            _ => return None,
        },
        // 7adcb7370022fcf26de6697dd371a37825084f07d32161a68207d0547c0b8368
        "CACNA1S" => match allele {
            "Reference" => "Normal function",
            "c.520C>T" | "c.3257G>A" => "Malignant Hyperthermia associated",
            _ => return None,
        },
        // e29b211544e29998c87cb007a1e2c1f2883c1ae6cc613dbc03ee2a10c81b248f
        "G6PD" => match allele {
            "202G>A_376A>G_1264C>G" | "Aachen" | "Alhambra" | "Amiens" |
            "Amsterdam" | "Arakawa" | "Asahikawa" | "Aveiro" |
            "Bangkok" | "Bangkok Noi" | "Bari" | "Beverly Hills, Genova, Iwate, Niigata, Yamaguchi" |
            "Brighton" | "Buenos Aires" | "Calvo Mackenna" | "Campinas" |
            "Chikugo" | "Cincinnati" | "Cleveland Corum" | "Clinic" |
            "Covao do Lobo" | "Durham" | "Figuera da Foz" | "Fukaya" |
            "Georgia" | "Guadalajara" | "Harilaou" | "Harima" |
            "Hartford" | "Honiara" | "Iowa, Walter Reed, Springfield" | "Iwatsuki" |
            "Japan, Shinagawa" | "Kawasaki" | "Kozukata" | "Krakow" |
            "La Jolla" | "Lille" | "Loma Linda" | "Lynwood" |
            "Madrid" | "Manhattan" | "Minnesota, Marion, Gastonia, LeJeune" | "Montpellier" |
            "Mt Sinai" | "Munich" | "Nara" | "Nashville, Anaheim, Portici" |
            "No name" | "North Dallas" | "Olomouc" | "Omiya" |
            "Pedoplis-Ckaro" | "Piotrkow" | "Plymouth" | "Praha" |
            "Puerto Limon" | "Rehevot" | "Riley" | "Riverside" |
            "Santiago" | "Santiago de Cuba, Morioka" | "Serres" | "Shinshu" |
            "Stonybrook" | "Sugao" | "Sumare" | "Sunderland" |
            "Suwalki" | "Swansea" | "Telti, Kobe" | "Tenri" |
            "Tokyo, Fukushima" | "Tomah" | "Tondela" | "Torun" |
            "Tsukui" | "Urayasu" | "Utrecht" | "Vancouver" |
            "Villeurbanne" | "Volendam" | "Wayne" | "West Virginia" |
            "Wexham" | "Wisconsin" => "I/Deficient with CNSHA",
            "A" | "B (reference)" | "Insuli" | "Mira d'Aire" |
            "Sao Borja" => "IV/Normal",
            "A- 202A_376G" | "A- 680T_376G" | "A- 968C_376G" | "Asahi" |
            "Aures" | "Bajo Maumere" | "Chinese-5" | "Gaohe" |
            "Guangzhou" | "Hammersmith" | "Ilesha" | "Kalyan-Kerala, Jamnaga, Rohini" |
            "Kambos" | "Kamiube, Keelung" | "Lages" | "Lagosanto" |
            "Mahidol" | "Malaga" | "Metaponto" | "Mexico City" |
            "Montalbano" | "Murcia Oristano" | "Musashino" | "Nanning" |
            "Neapolis" | "Nice" | "Orissa" | "Palestrina" |
            "Quing Yan" | "Rignano" | "Salerno Pyrgos" | "Seattle, Lodi, Modena, Ferrara II, Athens-like" |
            "Sibari" | "Sierra Leone" | "Sinnai" | "Split" |
            "Ube Konan" => "III/Deficient",
            "Abeno" | "Acrokorinthos" | "Amazonia" | "Anadia" |
            "Ananindeua" | "Andalus" | "Bao Loc" | "Belem" |
            "Cairo" | "Canton, Taiwan-Hakka, Gifu-like, Agrigento-like" | "Cassano" | "Chatham" |
            "Chinese-1" | "Coimbra Shunde" | "Cosenza" | "Costanzo" |
            "Crispim" | "Farroupilha" | "Flores" | "Fushan" |
            "Haikou" | "Hechi" | "Hermoupolis" | "Ierapetra" |
            "Kaiping, Anant, Dhon, Sapporo-like, Wosera" | "Kamogawa" | "Liuzhou" | "Ludhiana" |
            "Mediterranean Haplotype" | "Mediterranean, Dallas, Panama, Sassari, Cagliari, Birmingham" | "Miaoli" | "Mizushima" |
            "Namouru" | "Nankang" | "Naone" | "Nilgiri" |
            "Osaka" | "Partenope" | "Pawnee" | "Radlowo" |
            "Roubaix" | "S. Antioco" | "Santa Maria" | "Seoul" |
            "Shenzen" | "Songklanagarind" | "Surabaya" | "Taipei, Chinese-3" |
            "Toledo" | "Union,Maewo, Chinese-2, Kalo" | "Valladolid" | "Vanua Lava" |
            "Viangchan, Jammu" => "II/Deficient",
            "Dagua" | "Gidra" | "Gond" | "Laibin" |
            "Papua" | "Yunan" => "Uncertain function",
            _ => return None,
        },
        // 484e00eb27ba8a0579e3ec8e7c7c062eb3ce7655444cf8d1c72fe3f75c2744bd
        "MT-RNR1" => match allele {
            "Reference" | "m.827A>G" => "Normal risk of aminoglycoside-induced hearing loss",
            "m.663A>G" | "m.669T>C" | "m.747A>G" | "m.786G>A" |
            "m.807A>C" | "m.807A>G" | "m.839A>G" | "m.896A>G" |
            "m.930G>A" | "m.951G>A" | "m.960C>del" | "m.961T>G" |
            "m.961T>del" | "m.961T>del+Cn" | "m.988G>A" | "m.1189T>C" |
            "m.1243T>C" | "m.1520T>C" | "m.1537C>T" | "m.1556C>T" => "Uncertain risk of aminoglycoside-induced hearing loss",
            "m.1095T>C" | "m.1494C>T" | "m.1555A>G" => "Increased risk of aminoglycoside-induced hearing loss",
            _ => return None,
        },
        // 2fb458e75a673daa14bdaaad73dd8c41fa955c81646395bde4bc42044e2638c7
        "CFTR" => match allele {
            "711+3A->G" | "2789+5G->A" | "3272-26A->G" | "3849+10kbC->T" |
            "A120T" | "A234D" | "A349V" | "A455E" |
            "A1067T" | "D110E" | "D110H" | "D192G" |
            "D579G" | "D924N" | "D1152H" | "D1270N" |
            "E56K" | "E193K" | "E822K" | "E831X" |
            "F311L" | "F311del" | "F508C" | "F508C,S1251N" |
            "F1052V" | "F1074L" | "G178E" | "G178R" |
            "G194R(G>A)" | "G194R(G>C)" | "G314E" | "G551D" |
            "G551S" | "G576A" | "G970D" | "G1069R" |
            "G1244E" | "G1249R(G>A)" | "G1249R(G>C)" | "G1349D" |
            "H939R" | "H1375P" | "I148T" | "I175V" |
            "I807M" | "I1027T" | "I1139V" | "K1060T" |
            "L206W" | "L320V" | "L967S" | "L997F(G>C)" |
            "L997F(G>T)" | "L1480P" | "M152V" | "M952I(G>A)" |
            "M952I(G>C)" | "M952I(G>T)" | "M952T" | "P67L" |
            "Q237E" | "Q237H" | "Q359R" | "Q1291R" |
            "R74W" | "R75Q" | "R117C" | "R117G" |
            "R117H" | "R117L" | "R117P" | "R170H" |
            "R347H" | "R347L" | "R352Q" | "R553Q" |
            "R668C" | "R792G" | "R933G" | "R1070Q" |
            "R1070W" | "R1162L" | "R1283M" | "S549N" |
            "S549R(A>C)" | "S549R(T>G)" | "S589N" | "S737F" |
            "S945L" | "S977F" | "S1159F" | "S1159P" |
            "S1251N" | "S1255P" | "T338I" | "T1053I" |
            "V232D" | "V562I" | "V754M" | "V1293G" |
            "W1282R" | "Y1014C" | "Y1032C" => "ivacaftor responsive",
            "ivacaftor non-responsive CFTR sequence" => "ivacaftor non-responsive",
            _ => return None,
        },
        _ => return None,
    })
}
