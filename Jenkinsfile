pipeline {
    agent any

    options {
        timestamps()
        buildDiscarder(logRotator(numToKeepStr: '10'))
    }

    // "Declarative: Checkout SCM" la genera Jenkins sola
    // cuando el job es "Pipeline script from SCM".
    stages {
        stage('Build') {
            steps {
                sh 'java -version'
                sh 'mvn -B clean compile'
            }
        }

        stage('Test') {
            steps {
                sh 'mvn -B test -Dsurefire.reportFormat=plain -Dsurefire.useFile=false'
            }
            post {
                always {
                    junit 'target/surefire-reports/*.xml'
                }
            }
        }

        stage('Deliver') {
            steps {
                sh 'mvn -B package -DskipTests'
                // Sin preguntas: se pasan los tests por argumento y stdin va vacio
                sh 'java -jar target/programa8-1.0.jar todos < /dev/null'
                archiveArtifacts artifacts: 'target/*.jar', fingerprint: true
            }
        }
    }

    post {
        success { echo 'Programa 8 construido, probado y entregado.' }
        failure { echo 'Fallo alguna etapa; revisa el log de la consola.' }
    }
}
