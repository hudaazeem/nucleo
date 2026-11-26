const inputBox = document.getElementById("input");
const button = document.getElementById("start-button");
const codonTable = {
    "UUU": "F",
    "UUC": "F",
    "UUA": "L",
    "UUG": "L",
    "CUU": "L",
    "CUC": "L",
    "CUA": "L",
    "CUG": "L",
    "AUU": "I",
    "AUC": "I",
    "AUA": "I",
    "AUG": "M",
    "GUU": "V",
    "GUC": "V",
    "GUA": "V",
    "GUG": "V",

    "UCU": "S",
    "UCC": "S",
    "UCA": "S",
    "UCG": "S",
    "CCU": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACU": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCU": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",

    "UAU": "Y",
    "UAC": "Y",
    "UAA": "*",
    "UAG": "*",
    "CAU": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAU": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAU": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",

    "UGU": "C",
    "UGC": "C",
    "UGA": "*",
    "UGG": "W",
    "CGU": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGU": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGU": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G"
};
button.addEventListener("click", () => {
    var input = inputBox.value;

});

function sequenceStatistics(sequence){
    var length = sequence.length;
    var aCount = 0;
    var tCount = 0;
    var gCount = 0;
    var cCount = 0;

    for(let i = 0; i<sequence.length; i++){
        if(sequence.substring(i, i+1)==="A"){
            aCount++;
        }else if(sequence.substring(i, i+1)==="T"){
            tCount++;
        }else if(sequence.substring(i, i+1)==="G"){
            gCount++;
        }else{
            cCount++;
        }
        
    }


function sequenceStatistics(sequence){
    var length = sequence.length;
    var aCount = 0;
    var tCount = 0;
    var gCount = 0;
    var cCount = 0;

    for(let i = 0; i<sequence.length; i++){
        if(sequence.substring(i, i+1)==="A"){
            aCount++;
        }else if(sequence.substring(i, i+1)==="T"){
            tCount++;
        }else if(sequence.substring(i, i+1)==="G"){
            gCount++;
        }else{
            cCount++;
        }
        
    }

    var gcContent = Math.round(((cCount + gCount) / length) * 1000) / 10;
    var atContent = 100-gcContent;

    return{
        length: length,
        adenineCount: aCount,
        thymineCount: tCount,
        guanineCount: gCount,
        cytosineCount: cCount,
        gcContent: gcContent,
        atContent: atContent
    }
}

    var atContent = 100-gcContent;

    return{
        length: length,
        adenineCount: aCount,
        thymineCount: tCount,
        guanineCount: gCount,
        cytosineCount: cCount,
        gcContent: gcContent,
        atContent: atContent
    }
}

function sequenceConversion(sequence){
    var comp = "";
    var reverseComp = "";
    var rnaSequence = "";
    for(let i = 0; i<sequence.length; i++){
        if(sequence[i]==="A"){
            comp+="T";
        }else if(sequence[i]==="T"){
            comp+="A";
        }else if(sequence[i]==="G"){
            comp+="C";
        }else{
            comp+="G";
        }
    }
    for(let i = 0; i<sequence.length; i++){
        if(sequence[i]==="T"){
            rnaSequence+="U";
        }else{
            rnaSequence += sequence[i];
        }
    }

    for(let i = sequence.length-1; i>=0; i--){
        reverseComp+=comp[i];
    }

    return {
        complement: comp,
        reverseComplement: reverseComp,
        rnaSequence: rnaSequence
    }
}

function proteinTranslation(sequence){
    const rna = sequenceConversion(sequence).rnaSequence;
    let proteinSequence = "";
    for(let i = 0; i+2<rna.length; i=i+3){
        proteinSequence+=codonTable[rna.substring(i, i+3)];
    }

    return proteinSequence;
}

function sixFrameTranslation(sequence){
    const frame1 = proteinTranslation(sequence);
    const frame2 = proteinTranslation(sequence.substring(1));
    const frame3 = proteinTranslation(sequence.substring(2));
    const reverse = sequenceConversion(sequence).reverseComplement;
    const revFrame1 = proteinTranslation(reverse);
    const revFrame2 = proteinTranslation(reverse.substring(1));
    const revFrame3 = proteinTranslation(reverse.substring(2));
    return{
        frame1: frame1,
        frame2: frame2,
        frame3: frame3,
        reverseFrame1: revFrame1,
        reverseFrame2: revFrame2,
        reverseFrame3: revFrame3

    }

}